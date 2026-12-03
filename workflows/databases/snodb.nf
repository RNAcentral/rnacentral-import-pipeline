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
  // v3 peaks at 1.45 GB, over the cluster's 1 GB default
  memory '4 GB'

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
