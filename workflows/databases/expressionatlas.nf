process fetch_taxids {
  queue 'datamover'
  memory '8GB'

  input:
    tuple val(flag), path(experiments_path)

  output:
    path('taxids_to_fetch')

  script:
  """
  rnac expressionatlas get-taxids ${experiments_path} taxids_to_fetch
  """
}

process find_experiments {
  queue 'datamover'

  input:
    tuple val(flag), path(experiments_path)

  output:
    path('experiment_list')

  script:
  """
  find `readlink ${experiments_path}`/ -maxdepth 1 -name 'E*' -type d ! -empty > experiment_list
  """
}

process synchronize_cache {
  queue 'datamover'
  errorStrategy { task.exitStatus == 23 ? 'ignore' : 'terminate' }
  container ''

  input:
    tuple path(experiments_path), path(ea_cache_path)
  output:
    val('cache synchronized')

  when: params.databases.expressionatlas?.run

  script:
  """
  find `readlink ${experiments_path}`/ -maxdepth 1 -type d ! -readable -o -type d ! -executable | sort -u >> exclude_dirs

  rsync -qLrtvzm --ignore-errors \
  --exclude-from=exclude_dirs \
  --filter="+ *analytics.tsv" \
  --filter="+ */" \
  --filter="+ *condensed-sdrf.tsv" \
  --filter="+ *-tpms.tsv" \
  --filter="+ *-configuration.xml" \
  --filter="- *-transcripts-tpms.tsv" \
  --filter="- *" \
  `readlink ${experiments_path}`/ ${ea_cache_path}/ || true
  """
}

process fetch_lookup {
  memory '8GB'
  input:
    tuple path(query), path(taxids_to_fetch)

  output:
    path("lookup_dump.csv")

    script:
    """
    psql -f $query \$PGDATABASE | grep -Ev '^(CREATE TABLE|COPY [0-9]+)\$' > lookup_dump.csv
    """
}


process parse_tsvs {
  memory { 2.GB * task.attempt }
  // SLURM memory kills report no exit status, so retry on the attempt count
  errorStrategy { task.attempt <= 5 ? 'retry' : 'terminate' }
  maxRetries 5
  cpus 4

  input:
  tuple path(tsvs), path(lookup)

  output:
  path('genes_hit.ndjson')

  script:
  """
  rnac expressionatlas parse-dir ${tsvs} ${lookup} genes_hit.ndjson
  """

}

process group_and_convert {
  memory { 32.GB * task.attempt }
  cpus 16
  errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' }
  maxRetries 5
  input:
    tuple path(genes), path(lookup)

  output:
    path('*.{csv,parquet}')

  script:
  """
  rnac expressionatlas parse ${genes} ${lookup} .

  """
}


workflow expressionatlas {

  main:

  if( params.databases.expressionatlas?.run ) {
    channel.fromPath('files/import-data/expressionatlas/lookup-dump-query.sql') | set { lookup_sql }
    channel.of(params.databases.expressionatlas.remote) | set { tsv_path }
    channel.of(params.databases.expressionatlas.cache) | set { ea_cache }

    tsv_path.combine(ea_cache) | synchronize_cache |  set { cache_syncd }

    cache_syncd.combine(ea_cache) | fetch_taxids | set { taxids }
    cache_syncd.combine(ea_cache) | find_experiments | set { experiments }

    lookup_sql.combine(taxids) | fetch_lookup | set { lookup }

    experiments \
    | splitText \
    | combine(lookup) \
    | parse_tsvs \
    | collectFile \
    | combine (lookup) \
    | group_and_convert \
    | collect \
    | set {data}

  }
  else {
    channel.empty() | set { data }
  }

  emit: data
}


workflow {
  expressionatlas()
}
