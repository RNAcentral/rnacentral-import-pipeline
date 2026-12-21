process fetch {
  queue 'datamover'
  container ''

  output:
  path('snopy.json')

  when: params.databases.snopy?.run

  script:
  """
  cp ${params.databases.snopy.remote} snopy.json
  """
}

process parse {
  input:
  path(data)

  output:
  path('*.{csv,parquet}')

  when: params.databases.snopy?.run

  script:
  """
  rnac snopy parse $data .
  """
}

workflow snopy {
  main:
  fetch | parse | set { data }
  emit: data
}
