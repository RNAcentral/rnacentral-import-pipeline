process readme {
  publishDir "${params.export.ftp.publish}/genome_coordinates/", mode: 'copy'
  time '5m'
  memory '64 MB'

  input:
  path(raw)

  output:
  path('readme.txt')

  script:
  """
  cp $raw readme.txt
  """
}

process find_jobs {
  time '5m'
  memory '128 MB'

  input:
  path(query)

  output:
  path('coordinates.txt')

  script:
  """
  psql -v ON_ERROR_STOP=1 -f $query \$PGDATABASE > coordinates.txt
  """
}

process fetch {
  tag { "${assembly}-${species}" }
  maxForks 2
  time { 20.m * (2 ** (task.attempt - 1)) }
  memory '512 MB'
  errorStrategy 'retry'
  maxRetries 5

  input:
  tuple val(assembly), val(species), val(taxid), path(query)

  output:
  tuple val(assembly), val(species), path('result.json')

  script:
  """
  psql -v ON_ERROR_STOP=1 -v "assembly_id=$assembly" -f $query "\$PGDATABASE" > result.json
  """
}

process generate_bed {
  tag { "${assembly}-${species}" }
  publishDir "${params.export.ftp.publish}/genome_coordinates/bed/", mode: 'copy'
  time { 30.m * (2 ** (task.attempt - 1)) }
  memory { 2.GB * task.attempt }
  errorStrategy 'retry'
  maxRetries 3


  input:
  tuple val(assembly), val(species), path(raw_data)

  output:
  tuple val(assembly), path("${species}.${assembly}.bed.gz")

  script:
  """
  set -euo pipefail

  rnac ftp-export coordinates as-bed $raw_data |\
  sort -T . -k1,1 -k2,2n |\
  gzip > ${species}.${assembly}.bed.gz
  """
}

process generate_gff3 {
  tag { "${assembly}-${species}" }
  publishDir "${params.export.ftp.publish}/genome_coordinates/gff3", mode: 'copy'
  time { 30.m * (2 ** (task.attempt - 1)) }
  memory { 2.GB * task.attempt }
  errorStrategy 'retry'
  maxRetries 3

  input:
  tuple val(assembly), val(species), path(raw_data)

  output:
  tuple val(assembly), val(species), path("${species}.${assembly}.gff3.gz")

  script:
  """
  set -euo pipefail

  rnac ftp-export coordinates as-gff3 $raw_data - |\
  sort -T . -t"`printf '\\t'`" -k1,1 -k4,4n |\
  gzip > "${species}.${assembly}.gff3.gz"
  """
}

process generate_gff3_for_igv {
  tag { "${assembly}-${species}" }
  publishDir "${params.export.ftp.publish}/.genome-browser-dev", mode: 'copy'
  time { 30.m * (2 ** (task.attempt - 1)) }
  memory { 2.GB * task.attempt }
  errorStrategy 'retry'
  maxRetries 3

  input:
  tuple val(assembly), val(species), path(gff3)

  output:
  path("${species}.${assembly}.rnacentral.gff3.gz")

  script:
  """
  set -euo pipefail

  zcat $gff3 | sed s/noncoding_exon/exon/g | bgzip > "${species}.${assembly}.rnacentral.gff3.gz"
  """
}

process fetch_mrna {
  tag { "${assembly}-${species}" }
  maxForks 2
  time { 20.m * (2 ** (task.attempt - 1)) }
  memory '512 MB'
  errorStrategy 'retry'
  maxRetries 5

  input:
  tuple val(assembly), val(species), val(taxid), path(query)

  output:
  tuple val(assembly), val(species), path('mrna.json')

  script:
  """
  psql -v ON_ERROR_STOP=1 -v "assembly_id=$assembly" -f $query "\$PGDATABASE" > mrna.json
  """
}

// Takes the place of Ensembl's own annotation in the site's IGV, which looks
// for <species>.<assembly>.ensembl.gff3.gz beside the RNAcentral track.
process generate_mrna_gff3_for_igv {
  tag { "${assembly}-${species}" }
  publishDir "${params.export.ftp.publish}/.genome-browser-dev", mode: 'copy'
  time '30m'
  memory '2 GB'

  input:
  tuple val(assembly), val(species), path(raw_data)

  output:
  path("${species}.${assembly}.ensembl.gff3.gz")

  script:
  """
  set -euo pipefail

  rnac ftp-export coordinates mrna-as-gff3 $raw_data - |\
  sort -T . -t"`printf '\\t'`" -k1,1 -k4,4n |\
  bgzip > "${species}.${assembly}.ensembl.gff3.gz"
  """
}

process index_gff3 {
  publishDir "${params.export.ftp.publish}/.genome-browser-dev", mode: 'copy'
  time '5m'
  memory '256 MB'
  input:
  path(gff)

  output:
  path("${gff.baseName}.gz.{tbi,csi}"), optional: true
  script:
  """
  tabix -p gff $gff || tabix -C -p gff $gff
  """
}

process coordinates_example {
  publishDir "${params.export.ftp.publish}/genome_coordinates/", mode: 'copy'
  time '5m'
  memory '256 MB'

  input:
  path(files)

  output:
  path('example.txt')

  script:
  """
  set -euo pipefail

  for f in $files; do
    echo "==> \$f <=="
    zcat \$f | head || true
  done > example.txt
  """
}

workflow export_coordinates {
  main:
  channel.fromPath('files/ftp-export/genome_coordinates/known-coordinates.sql') | set { known }
  channel.fromPath('files/ftp-export/genome_coordinates/query.sql') | set { query }
  channel.fromPath('files/ftp-export/genome_coordinates/mrna.sql') | set { mrna_query }

  readme(channel.fromPath('files/ftp-export/genome_coordinates/readme.mkd'))

  known | find_jobs | splitCsv | set { jobs }

  jobs \
  | combine(query) \
  | fetch \
  | filter { _a, _s, fn -> !fn.isEmpty() } \
  | set { coordinates }

  coordinates | generate_bed
  coordinates | generate_gff3
  jobs \
  | combine(mrna_query) \
  | fetch_mrna \
  | filter { _a, _s, fn -> !fn.isEmpty() } \
  | generate_mrna_gff3_for_igv \
  | set { mrna_gff3 }

  generate_gff3.out | generate_gff3_for_igv | mix(mrna_gff3) | index_gff3

  generate_bed.out.map { _a, bed -> bed } \
  | mix(generate_gff3.out.map { _a, _s, gff3 -> gff3 }) \
  | filter { f -> f.name.startsWith('homo_sapiens.') } \
  | collect(sort: true) \
  | coordinates_example

  emit: generate_bed.out.mix(generate_gff3.out, index_gff3.out)
}
