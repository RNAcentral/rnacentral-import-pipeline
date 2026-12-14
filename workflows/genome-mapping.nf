#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

process setup {
  // Read species.json from /nfs, which only a datamover node sees, instead of the flaky FTP.
  queue 'datamover'
  containerOptions "${params.common_container} --bind /nfs:/nfs"

  input:
  val(_flag)
  path(query)

  output:
  path('species.csv')

  when: params.genome_mapping?.run

  script:
  """
  psql -v ON_ERROR_STOP=1 -f "$query" "\$PGDATABASE" > assemblies.csv
  rnac genome-mapping remote-files --location '${params.databases.ensembl.nfs_path}/species.json' assemblies.csv species.csv
  """
}

process fetch_unmapped_sequences {
  tag { species }
  maxForks params.genome_mapping.fetch_unmapped_sequences.directives.maxForks
  memory '10GB'

  input:
  tuple val(species), val(assembly_id), val(taxid), val(_genome_url), val(_gff_url), path(possible_query), path(mapped_query), path(query)

  output:
  tuple val(species), path('parts/*.fasta'), emit: chunks
  tuple val(species), path('long.fasta'), emit: long

  script:
  def blat_max = params.genome_mapping.blat.max_length
  """
  set -euo pipefail

  psql \
    -v ON_ERROR_STOP=1 \
    -v taxid=$taxid \
    -v min_length=${params.genome_mapping.min_length} \
    -v max_length=${params.genome_mapping.max_length} \
    -f "$possible_query" \
    "\$PGDATABASE" | sort -T . > possible

  psql \
    -v ON_ERROR_STOP=1 \
    -v assembly_id=$assembly_id \
    -f "$mapped_query" \
    "\$PGDATABASE" | sort -T . -u > mapped

  mkdir parts

  comm -23 possible mapped | awk 'BEGIN { FS="_"; OFS="," } { print \$1, \$0 }' > urs-to-compute
  if [[ -s urs-to-compute ]]; then
    psql -q -v ON_ERROR_STOP=1 -f "$query" "\$PGDATABASE" > raw.json
    json2fasta raw.json rnacentral.fasta
    # Long, repeat-rich sequences take blat days per chunk; minimap2 maps them in seconds
    seqkit seq -M ${blat_max} rnacentral.fasta > short.fasta
    seqkit seq -m ${blat_max + 1} rnacentral.fasta > long.fasta
    # seqkit shuffle exits 255 on an empty file
    if [[ -s short.fasta ]]; then
      seqkit shuffle --two-pass short.fasta > shuffled.fasta
      split-sequences \
        --max-nucleotides ${params.genome_mapping.fetch_unmapped_sequences.nucleotides_per_chunk} \
        --max-sequences ${params.genome_mapping.fetch_unmapped_sequences.sequences_per_chunk} \
          shuffled.fasta parts
    fi
  else
    touch long.fasta
  fi
  ls parts/*.fasta > /dev/null 2>&1 || touch parts/empty.fasta
  """
}

process get_browser_coordinates {
  tag { species }
  memory { params.genome_mapping.download_genome.directives.memory }
  publishDir "${params.export.ftp.publish}/.genome-browser-dev", mode: 'copy'
  // /nfs mirrors the Ensembl FTP and only a datamover node sees it.
  queue 'datamover'
  containerOptions "${params.common_container} --bind /nfs:/nfs"
  errorStrategy 'ignore'

  input:
  tuple val(species), val(assembly), val(taxid), val(_genome_url), val(gff_url)

  output:
  path("${species}.${assembly}.ensembl.gff3.gz"), optional: true

  script:
  def gff_path = gff_url.replace(params.databases.ensembl.ftp_url, params.databases.ensembl.nfs_path)
  """
  set -o pipefail

  gzip -dc '${gff_path}' > "${species}.${assembly}.gff3"

  (grep "^#" "${species}.${assembly}.gff3"; grep -v "^#" "${species}.${assembly}.gff3" |\
    sort -T . -t"`printf '\\t'`" -k1,1 -k4,4n) |\
    bgzip > "${species}.${assembly}".ensembl.gff3.gz

  rm "${species}.${assembly}.gff3"
  """
}

process index_gff3 {
  publishDir "${params.export.ftp.publish}/.genome-browser-dev", mode: 'copy'

  input:
  path(gff)

  output:
  path("${gff.baseName}.gz.{tbi,csi}"), optional: true
  script:
  """
  tabix -p gff $gff || tabix -C -p gff $gff
  """
}

process download_genome {
  tag { species }
  memory { params.genome_mapping.download_genome.directives.memory }
  // /nfs mirrors the Ensembl FTP and only a datamover node sees it.
  queue 'datamover'
  containerOptions "${params.common_container} --bind /nfs:/nfs"
  errorStrategy 'ignore'

  input:
  tuple val(species), val(assembly), val(taxid), val(genome_url), val(gff_url)

  output:
  tuple val(species), val(assembly), path("${species}.${assembly}.fa"), optional: true

  script:
  def genome_path = genome_url.replace(params.databases.ensembl.ftp_url, params.databases.ensembl.nfs_path)
  def gff_path = gff_url.replace(params.databases.ensembl.ftp_url, params.databases.ensembl.nfs_path)
  """
  set -o pipefail

  psql -c "UPDATE ensembl_assembly SET selected_genome=false WHERE assembly_id='${assembly}';" \$PGDATABASE

  # The genome is BGZF, which gzip reads as ordinary multi-member gzip.
  gzip -dc '${genome_path}' > genome.fa

  # The genome holds alt haplotypes and patches; the geneset's sequence-regions are the primary assembly.
  zgrep '^##sequence-region' '${gff_path}' | awk '{ print \$2 }' > primary.names || true
  if [[ -s primary.names ]]; then
    samtools faidx genome.fa
    samtools faidx -r primary.names genome.fa > ${species}.${assembly}.fa
    rm genome.fa genome.fa.fai
  else
    mv genome.fa ${species}.${assembly}.fa
  fi
  """
}

process blat_index {
  tag { species }
  memory { params.genome_mapping.download_genome.directives.memory * task.attempt }
  errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' }

  input:
  tuple val(species), val(assembly), path("${species}_${assembly}.fa")

  output:
  tuple val(species),
        val(assembly),
        path("${species}_${assembly}.shard-*.2bit"),
        path("${species}_${assembly}.shard-*.ooc")

  script:
  def genome = "${species}_${assembly}.fa"
  // blat indexes the whole target in one 32-bit coordinate space and aborts on
  // anything past 2^32 bases, which is most of the polyploid plants. Cutting
  // the target on whole-sequence boundaries keeps every psl offset valid, so
  // the shards align independently and their hits merge as they are.
  // Assemblies under the limit produce a single shard and one index, as before.
  """
  set -o pipefail

  samtools faidx $genome
  rnac genome-mapping blat shard-plan \
    --max-bases ${params.genome_mapping.blat.max_shard_bases} \
    ${genome}.fai plan

  for names in plan/shard-*.names; do
    shard="${species}_${assembly}.\$(basename "\$names" .names)"
    samtools faidx -r "\$names" $genome > "\$shard.fa"
    faToTwoBit -noMask "\$shard.fa" "\$shard.2bit"
    blat \
      -makeOoc="\$shard.ooc" \
      -stepSize=${params.genome_mapping.blat.options.step_size} \
      -repMatch=${params.genome_mapping.blat.options.rep_match} \
      -minScore=${params.genome_mapping.blat.options.min_score} \
      "\$shard.fa" /dev/null /dev/null
    rm "\$shard.fa"
  done
  """
}

process index_genome_for_browser {
  publishDir "${params.export.ftp.publish}/.genome-browser-dev", mode: 'copy'

  input:
  tuple val(assembly), path(genome)

  output:
  tuple path("${genome}"), path("${genome.baseName}.fa.fai")

  script:
  """
  samtools faidx $genome
  psql -c "UPDATE ensembl_assembly SET selected_genome=true WHERE assembly_id='${assembly}';" \$PGDATABASE
  """
}

process blat {
  tag { "${species}-${genome.baseName}-${chunk.baseName}" }
  // A shard holds up to max_shard_bases in memory, so an OOM retried at the
  // same size just fails again until maxRetries drops the chunk.
  memory { params.genome_mapping.blat.directives.memory * task.attempt }
  errorStrategy { task.exitStatus in [137, 140, 143] && task.attempt <= 3 ? 'retry' : 'ignore' }
  // Measured over a full run: chunks take 14m to 4h46 and the old 15m/60m rungs
  // timed out 532 attempts before reaching the 24h one that always succeeded.
  time { task.attempt == 1 ? 6.h : 24.h }
  maxRetries 3

  input:
  tuple val(species), val(assembly), path(genome), path(ooc), path(chunk)

  output:
  tuple val(species), path('selected.json'), emit: hits
  path "attempted.${params.writer_format}", emit: attempted

  script:
  def attempted_out = "attempted.${params.writer_format}"
  """
  set -o pipefail

  blat \
    -ooc=$ooc \
    -noHead \
    -q=rna \
    -stepSize=${params.genome_mapping.blat.options.step_size} \
    -repMatch=${params.genome_mapping.blat.options.rep_match} \
    -minScore=${params.genome_mapping.blat.options.min_score} \
    -minIdentity=${params.genome_mapping.blat.options.min_identity} \
    $genome $chunk output.psl

  sort -k 10 output.psl |\
    rnac genome-mapping blat serialize $assembly - - |\
    rnac genome-mapping blat select - selected.json

  rnac genome-mapping create-attempted $chunk $assembly $attempted_out
  """
}

process minimap2 {
  tag { species }
  // Barley peaked at 35GB; SLURM kills reach Nextflow with no exit status, so retry on attempt
  memory { 48.GB * task.attempt }
  cpus 8
  errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
  maxRetries 2

  input:
  tuple val(species), val(assembly), path(genome), path(sequences)

  output:
  tuple val(species), path('selected.json'), emit: hits
  path "attempted.${params.writer_format}", emit: attempted

  script:
  def attempted_out = "attempted.${params.writer_format}"
  """
  set -o pipefail

  minimap2 -x splice:hq -c -t ${task.cpus} $genome $sequences |\
    rnac genome-mapping paf-to-psl - - |\
    sort -k 10 |\
    rnac genome-mapping blat serialize $assembly - - |\
    rnac genome-mapping blat select - selected.json

  rnac genome-mapping create-attempted $sequences $assembly $attempted_out
  """
}

process select_mapped_locations {
  tag { species }
  memory { '20GB' }

  input:
  tuple val(species), path('selected*.json')

  output:
  path("locations.${params.writer_format}")

  script:
  def out = "locations.${params.writer_format}"
  """
  set -o pipefail

  find . -name 'selected*.json' |\
    xargs cat |\
    rnac genome-mapping blat select --sort - - |\
    rnac genome-mapping blat as-importable - $out
  """
}

process load_mapping {
  memory 6.GB
  maxForks 1

  input:
  path("raw*.${params.writer_format}")
  path(ctl)
  path(post_load)
  path("attempted*.${params.writer_format}")
  path(attempted_ctl)
  path(attempted_post_load)

  output:
  val('done')

  script:
  if (params.writer_format == 'parquet') {
    """
    load-parquet load_genome_mapping 'raw*.parquet' \\
      --truncate \\
      --post-load $post_load
    load-parquet load_genome_mapping_attempted 'attempted*.parquet' \\
      --truncate \\
      --post-load $attempted_post_load
    """
  } else {
    """
    split-and-load $ctl 'raw*.csv' ${params.import_data.chunk_size} genome-mapping
    split-and-load $attempted_ctl 'attempted*.csv' ${params.import_data.chunk_size} genome-mapping-attempted
    """
  }
}

workflow genome_mapping {
  take: ready
  main:
    channel.fromPath('files/genome-mapping/find_species.sql').set { find_species }
    channel.fromPath('files/genome-mapping/possible.sql').set { possible_sql }
    channel.fromPath('files/genome-mapping/get-mapped.sql').set { mapped_sql }
    channel.fromPath('files/genome-mapping/find-unmapped.sql').set { unmapped_sql }
    channel.fromPath('files/genome-mapping/load.ctl').set { hits_ctl }
    channel.fromPath('files/genome-mapping/post-load.sql').set { post_load }
    channel.fromPath('files/genome-mapping/attempted.ctl').set { attempted_ctl }
    channel.fromPath('files/genome-mapping/attempted-post-load.sql').set { attempted_post_load }

    if (params.genome_mapping.run) {
      setup(ready, find_species) \
      | splitCsv \
      | filter { s, _a, _t, _g, _f -> !params.genome_mapping.species_excluded_from_mapping.contains(s) } \
      | set { genome_info }

      genome_info \
      | combine(possible_sql) \
      | combine(mapped_sql) \
      | combine(unmapped_sql) \
      | fetch_unmapped_sequences

      fetch_unmapped_sequences.out.chunks.set { split_sequences }

      genome_info \
      | download_genome \
      | set { genomes }

      genome_info | get_browser_coordinates | index_gff3

      genomes \
      | map { _s, _a, genome -> [_a, genome] } \
      | index_genome_for_browser

      genomes
      | blat_index \
      | join(split_sequences) \
      | flatMap { species, assembly, indexes, oocs, chunks ->
        def indexList = indexes instanceof List ? indexes : [indexes]
        def oocList = oocs instanceof List ? oocs : [oocs]
        def chunkList = chunks instanceof List ? chunks : [chunks]
        // Both globs are sorted by name and the shards are numbered, so the
        // .2bit and .ooc of a shard line up.
        def shards = [indexList, oocList].transpose()
        [shards, chunkList]
          .combinations()
          .collect { shard, chunk -> [species, assembly] + shard + [chunk] }
      } \
      | filter { _s, _a, _g, _o, chunk -> !chunk.isEmpty() } \
      | blat

      genomes \
      | join(fetch_unmapped_sequences.out.long) \
      | filter { _s, _a, _g, sequences -> !sequences.isEmpty() } \
      | minimap2

      blat.out.hits | mix(minimap2.out.hits) | groupTuple | select_mapped_locations | collect | set { hits }
      blat.out.attempted | mix(minimap2.out.attempted) | collect | set { attempted }

      load_mapping(hits, hits_ctl, post_load, attempted, attempted_ctl, attempted_post_load) | set { done }
    } else {
      channel.of('genome-mapping skipped') | set { done }
    }
  emit: done
}

workflow {
  genome_mapping(channel.from('ready'))
}
