process fetch {
  queue 'datamover'
  container ''

  output:
  path('lncbase.json')

  when: params.databases.lncbase?.run

  script:
  """
  cp ${params.databases.lncbase.remote} lncbase.json
  """
}

process parse {
  input:
  path(data)

  output:
  path('*.{csv,parquet}')

  when: params.databases.lncbase?.run

  script:
  """
  rnac lncbase parse $data .
  """
}

workflow lncbase {
  main:
  fetch | parse | set { data }
  emit: data
}
