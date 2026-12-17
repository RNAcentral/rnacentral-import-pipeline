#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process build_ranges {
  input:
  val(_flag)

  output:
  path('ranges.csv')

  when:
  params.repeatmasker?.run

  script:
  def chunk_size = params.repeatmasker.db_chunk_size
  """
  rnac upi-ranges --table-name rna $chunk_size ranges.csv
  """
}

process dfam_tree {
  container "${params.repeatmasker.container}"
  containerOptions params.repeatmasker.container_options

  input:
  val(_flag)

  output:
  path('dfam-tree.txt')

  when:
  params.repeatmasker?.run

  script:
  """
  famdb.py -i /rna/RepeatMasker/Libraries/famdb lineage -d root > dfam-tree.txt
  """
}

process map_taxa {
  memory 8.GB

  input:
  path(tree)

  output:
  path('taxa.tsv')

  script:
  """
  psql -v ON_ERROR_STOP=1 -c "COPY (SELECT id, lineage FROM rnc_taxonomy) TO STDOUT" "\$PGDATABASE" > taxonomy.tsv
  rnac repeatmasker map-taxa taxonomy.tsv $tree taxa.tsv
  """
}

process find_sequences {
  maxForks params.repeatmasker.query_max_forks
  // split holds a whole id range in memory; ranges of long sequences need more
  memory { 4.GB * task.attempt }
  errorStrategy 'retry'
  maxRetries 2

  input:
  tuple val(min), val(max), path(query), path(taxa)

  output:
  path('sequences/*.fasta'), optional: true

  when:
  params.repeatmasker?.run

  script:
  """
  psql -v ON_ERROR_STOP=1 -v "min=$min" -v "max=$max" -v "min_len=${params.repeatmasker.min_len}" -f "$query" "\$PGDATABASE" > raw.json
  rnac repeatmasker split raw.json $taxa ${params.repeatmasker.chunk_size} sequences
  """
}

process repeatmasker_scan {
  tag { "$taxon" }
  container "${params.repeatmasker.container}"
  containerOptions params.repeatmasker.container_options
  // nhmmscan on long sequences against large libraries (e.g. mammals) outgrows the 1 GB default.
  // A chunk that still fails is dropped: with no result rows, its sequences are rescanned next run.
  memory { 8.GB * task.attempt }
  errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
  maxRetries 2

  input:
  tuple val(taxon), path(parts, stageAs: 'part*.fasta')

  output:
  tuple path('sequences.fasta'), path('sequences.fasta.out')

  script:
  """
  cat part*.fasta > sequences.fasta
  # The taxon's own and ancestral families only: -species would add every descendant's too
  famdb.py -i /rna/RepeatMasker/Libraries/famdb families $taxon --curated --ancestors --include-class-in-name -f hmm | hmm-with-ga > library.hmm
  # A taxon without HMMs (root's families are consensus only) is not scanned
  if grep -q '^NAME' library.hmm; then
    # -nolow: skip simple/low-complexity repeats, which hit most long RNAs and
    # are not what the repetitive-region flag is meant to catch.
    RepeatMasker -engine hmmer -lib library.hmm -nolow -pa ${params.repeatmasker.cpus} -dir . sequences.fasta
  fi
  # RepeatMasker omits the .out file when a chunk has zero hits; create an empty
  # one so the parser still emits absence rows for every scanned sequence.
  touch sequences.fasta.out
  """
}

process parse_results {
  input:
  tuple path(sequences), path(repeatmasker_out)

  output:
  path("results.${params.writer_format}"), emit: results
  path("features.${params.writer_format}"), emit: features

  script:
  """
  rnac repeatmasker parse $sequences $repeatmasker_out .
  """
}

process store_results {
  memory 9.GB

  input:
  path("repeatmasker-results*.${params.writer_format}")
  path("repeatmasker-features*.${params.writer_format}")
  path(result_ctl)
  path(feature_ctl)
  path(result_post_load)
  path(feature_post_load)

  when:
  params.repeatmasker?.load

  script:
  if (params.writer_format == 'parquet')
    """
    load-parquet load_repeatmasker 'repeatmasker-results*.parquet' \\
      --truncate \\
      --post-load $result_post_load
    load-parquet load_repeatmasker_features 'repeatmasker-features*.parquet' \\
      --truncate \\
      --post-load $feature_post_load
    """
  else
    """
    split-and-load $result_ctl 'repeatmasker-results*.csv' ${params.import_data.chunk_size} repeatmasker-results
    split-and-load $feature_ctl 'repeatmasker-features*.csv' ${params.import_data.chunk_size} repeatmasker-features
    """
}

// Files of one taxon come from every id range, mostly tiny; scan them in batches of about bytes_per_scan
def batches(files) {
  def out = [[]]
  def size = 0
  files.each { f ->
    if (size >= params.repeatmasker.bytes_per_scan) {
      out << []
      size = 0
    }
    out[-1] << f
    size += f.size()
  }
  return out
}

workflow repeatmasker {
  take: _flag
  main:
    if( !params.repeatmasker.run ) {
      channel.of('repeatmasker skipped') | set { done }
    } else {

    def query = file(params.repeatmasker.query)
    def result_ctl = file('files/repeatmasker/repeatmasker.ctl')
    def feature_ctl = file('files/repeatmasker/features.ctl')
    def result_post_load = file('files/repeatmasker/results-post-load.sql')
    def feature_post_load = file('files/repeatmasker/features-post-load.sql')

    channel.of('ready') | dfam_tree | map_taxa | first | set { taxa }

    channel.of('ready') \
      | build_ranges \
      | splitCsv \
      | map { _table, min, max -> [min, max, query] } \
      | combine(taxa) \
      | find_sequences \
      | flatten \
      | map { f -> [f.name.tokenize('-')[0], f] } \
      | groupTuple \
      | flatMap { taxon, files -> batches(files).collect { batch -> [taxon, batch] } } \
      | repeatmasker_scan \
      | parse_results

    parse_results.out.results | collect | set { results }
    parse_results.out.features | collect | set { features }

    store_results(results, features, result_ctl, feature_ctl, result_post_load, feature_post_load)
    results | map { _r -> 'repeatmasker done' } | first | set { done }
    }
  emit: done
}

workflow {
  repeatmasker(channel.of('ready'))
}
