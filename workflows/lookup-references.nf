process merge_and_split_all_publications {
  memory { 8.GB * task.attempt }
  errorStrategy 'retry'
  maxRetries 2

  input:
  // Inputs may arrive as either CSV (legacy) or Parquet (writer_format=parquet),
  // depending on what the upstream parsers emitted; split-ids reads either.
  // Staging name, not a glob: see lookup-ontology-info.nf.
  path("ref_ids*.${params.writer_format}")

  output:
  // No ids at all -> no chunks, so nothing to look up.
  path('split-refs/*.parquet', optional: true)

  script:
  """
  rnac europepmc split-ids --chunks ${params.lookup_publications.maxForks} split-refs ref_ids*.${params.writer_format}
  """
}

process fetch_publications {
  queue 'datamover'
  memory 8.GB
  container ''

  output:
  path('out')

  when: params.get('needs_publications', false)

  script:
  """
  cp /nfs/ftp/public/databases/pmc/PMCOALiteMetadata/PMCOALiteMetadata.tgz .
  tar xvf PMCOALiteMetadata.tgz
  """
}

process lookup_publications {
  memory 6.GB
  maxForks params.lookup_publications.maxForks

  input:
  tuple path(refs), path(pubs)

  output:
  path("references.${params.writer_format}")

  script:
  def out = "references.${params.writer_format}"
  """
  rnac europepmc stream-lookup --ignore-missing --allow-fallback $pubs $refs $out
  """
}

workflow lookup_ref_ids {
  take: ref_ids

  main:
    if (params.get('needs_publications', false)) {
      ref_ids \
      | collect \
      | merge_and_split_all_publications \
      | flatten \
      | combine(fetch_publications()) \
      | lookup_publications \
      | set { publications }
    } else {
      channel.empty() | set { publications }
    }

  emit: publications
}
