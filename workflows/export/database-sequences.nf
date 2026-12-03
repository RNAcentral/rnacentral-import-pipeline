#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process find_dbs {
  input:
  path(query)

  output:
  path('dbs.txt')

  script:
  """
  psql -v ON_ERROR_STOP=1 -f "$query" "\$PGDATABASE" > dbs.txt
  """
}

// One pass over the active sequences, fanned out into one JSON-lines file per
// expert database that has any (<dbid>.json, from xref.dbid). Replaces one
// unindexed `ILIKE '%<name>%'` scan of rnc_rna_precomputed per database.
process dump_databases {
  input:
  path(query)

  output:
  path('dumps/*.json')

  script:
  """
  set -euo pipefail
  psql -v ON_ERROR_STOP=1 -f "$query" "\$PGDATABASE" | split-by-database.py dumps
  """
}

// The per-database dumps, shared by the FTP by-database FASTA and the sequence
// search export: one (display name, raw.json) per database with active sequences.
workflow database_sequences {
  main:
    channel.fromPath('files/ftp-export/sequences/databases.sql') \
    | find_dbs \
    | splitCsv \
    | set { names }

    channel.fromPath('files/ftp-export/sequences/database-specific.sql') | dump_databases
  emit:
    dump_databases.out
      .flatten()
      .map { f -> [f.baseName, f] }
      .join(names)
      .map { _dbid, f, name -> [name, f] }
}
