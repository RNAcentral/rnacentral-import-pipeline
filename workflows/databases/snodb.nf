process fetch {
  queue 'datamover'
  container ''

  output:
  path('snodb.json')

  when: params.databases.snodb?.run

  script:
  """
  cp ${params.databases.snodb.remote} snodb.json
  """
}

process parse {
  input:
  path(data)

  output:
  path('*.{csv,parquet}')

  when: params.databases.snodb?.run

  script:
  """
  rnac snodb parse $data .
  """
}

workflow snodb {
  main:
  fetch | parse | set { data }
  emit: data
}
