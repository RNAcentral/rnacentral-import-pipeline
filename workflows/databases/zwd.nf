process fetch {
  queue 'datamover'
  container ''

  output:
  path('zwd.json')

  when: params.databases.zwd?.run

  script:
  """
  cp ${params.databases.zwd.remote} zwd.json
  """
}

process parse {
  input:
  path(context)
  path(data)

  output:
  path('*.{csv,parquet}')

  when: params.databases.zwd?.run

  script:
  """
  rnac zwd parse $context $data .
  """
}

workflow zwd {
  take: context
  main:
    parse(context, fetch()) | set { data }
  emit: data
}
