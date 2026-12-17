process find_chunks {
  executor 'local'

  output:
  path('chunks')

  script:
  """
  rnac ftp-export ensembl-ranges ${params.export.ftp.ensembl.chunk_size} ${params.export.ftp.ensembl.max_xrefs} chunks
  """
}

process query_chunk {
  maxForks params.export.ftp.ensembl.maxForks

  input:
  tuple val(table), val(min), val(max), path(query)

  output:
  tuple val(min), val(max), path('raw_xrefs.json')

  script:
  """
  psql -v ON_ERROR_STOP=1 -f $query --variable min=$min --variable max=$max "\$PGDATABASE" > raw_xrefs.json
  """
}

process process_chunk {
  publishDir "${params.export.ftp.publish}/json/", mode: 'copy'
  memory '2GB'
  input:
  tuple val(min), val(max), file(raw), path(schema)

  output:
  path("ensembl-xref-$min-${max}.json.gz"), optional: true

  script:
  """
  rnac ftp-export ensembl --schema=$schema $raw ensembl-xref-$min-${max}.json
  # No file is written when a chunk has no valid records.
  [ ! -e ensembl-xref-$min-${max}.json ] || bgzip ensembl-xref-$min-${max}.json
  """
}

process ensembl_example {
  publishDir "${params.export.ftp.publish}/json/", mode: 'copy'
  memory '4 GB'

  input:
  path(json)
  path('template.txt')

  output:
  path('example.txt')
  path('readme.txt')

  script:
  """
  zcat $json | python3 -c 'import json, sys; json.dump([e for e in json.load(sys.stdin) if e["xrefs"]][:2], sys.stdout, indent=2)' > example.txt
  cat template.txt > readme.txt
  """
}

workflow ensembl_export {
  main:
  channel.fromPath('files/ftp-export/ensembl/schema.json') | set { schema }
  channel.fromPath('files/ftp-export/ensembl/ensembl-xrefs.sql') | set { query }

  find_chunks \
  | splitCsv \
  | combine(query) \
  | query_chunk \
  | filter { _min, _max, xrefs -> !xrefs.isEmpty() } \
  | combine(schema) \
  | process_chunk

  ensembl_example(process_chunk.out.first(), channel.fromPath('files/ftp-export/ensembl/readme.txt'))

  emit: process_chunk.out.mix(ensembl_example.out[0])
}
