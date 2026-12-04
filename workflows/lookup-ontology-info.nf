process lookup {
  memory { 4.GB * task.attempt }
  errorStrategy 'retry'
  maxRetries 3

  input:
  // CSV (legacy) or Parquet (writer_format=parquet) emissions of terms;
  // `rnac ols lookup-terms` reads either and merges/dedups them itself.
  // Brace globs are illegal as *staging* names: nextflow substitutes the index
  // but leaves {csv,parquet} literal, and the shell expands it into two ln
  // targets. Use the active format, as everywhere else.
  path("terms*.${params.writer_format}")

  output:
  path("ontology_terms.${params.writer_format}")

  script:
  """
  rnac ols lookup-terms terms*.${params.writer_format} ontology_terms.${params.writer_format}
  """
}


workflow batch_lookup_ontology_information {
  take: term_ids

  main:
    term_ids | collect | lookup | set { term_info }
  emit: term_info
}
