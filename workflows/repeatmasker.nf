#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process build_ranges {
  input:
  val(_flag)

  output:
  path('ranges.csv')

  when:
  params.repeatmasker?.run

  script:
  def chunk_size = params.repeatmasker.db_chunk_size
  """
  rnac upi-ranges --table-name rna $chunk_size ranges.csv
  """
}

process find_sequences {
  input:
  tuple val(min), val(max), path(query)

  output:
  path('sequences/*.fasta'), optional: true

  when:
  params.repeatmasker?.run

  script:
  """
  psql -v ON_ERROR_STOP=1 -v "min=$min" -v "max=$max" -v "min_len=${params.repeatmasker.min_len}" -f "$query" "\$PGDATABASE" > raw.json
  mkdir sequences
  split --lines=${params.repeatmasker.chunk_size} --additional-suffix='.fasta' --filter '${workflow.launchDir}/bin/json2fasta.py - - >> \$FILE' raw.json sequences/seq-
  """
}

process repeatmasker_scan {
  tag { "$sequences" }
  container "${params.repeatmasker.container}"
  containerOptions params.repeatmasker.container_options

  input:
  path(sequences)

  output:
  tuple path(sequences), path("${sequences}.out")

  script:
  """
  # -nolow: skip simple/low-complexity repeats, which hit most long RNAs and
  # are not what the repetitive-region flag is meant to catch.
  RepeatMasker -engine hmmer -species root -nolow -pa ${params.repeatmasker.cpus} -dir . $sequences
  # RepeatMasker omits the .out file when a chunk has zero hits; create an empty
  # one so the parser still emits absence rows for every scanned sequence.
  touch ${sequences}.out
  """
}

process parse_results {
  input:
  tuple path(sequences), path(repeatmasker_out)

  output:
  path("results.${params.writer_format}"), emit: results
  path("features.${params.writer_format}"), emit: features

  script:
  """
  rnac repeatmasker parse $sequences $repeatmasker_out .
  """
}

process store_results {
  memory 9.GB

  input:
  path("repeatmasker-results*.${params.writer_format}")
  path("repeatmasker-features*.${params.writer_format}")
  path(result_ctl)
  path(feature_ctl)
  path(result_post_load)
  path(feature_post_load)

  when:
  params.repeatmasker?.load

  script:
  if (params.writer_format == 'parquet')
    """
    load-parquet load_repeatmasker 'repeatmasker-results*.parquet' \\
      --truncate \\
      --post-load $result_post_load
    load-parquet load_repeatmasker_features 'repeatmasker-features*.parquet' \\
      --truncate \\
      --post-load $feature_post_load
    """
  else
    """
    split-and-load $result_ctl 'repeatmasker-results*.csv' ${params.import_data.chunk_size} repeatmasker-results
    split-and-load $feature_ctl 'repeatmasker-features*.csv' ${params.import_data.chunk_size} repeatmasker-features
    """
}

workflow repeatmasker {
  take: _flag
  main:
    if( !params.repeatmasker.run ) {
      channel.of('repeatmasker skipped') | set { done }
    } else {

    def query = file(params.repeatmasker.query)
    def result_ctl = file('files/repeatmasker/repeatmasker.ctl')
    def feature_ctl = file('files/repeatmasker/features.ctl')
    def result_post_load = file('files/repeatmasker/results-post-load.sql')
    def feature_post_load = file('files/repeatmasker/features-post-load.sql')

    channel.of('ready') \
      | build_ranges \
      | splitCsv \
      | map { _table, min, max -> [min, max, query] } \
      | find_sequences \
      | flatMap { seqs -> (seqs instanceof ArrayList) ? seqs : [seqs] } \
      | repeatmasker_scan \
      | parse_results

    parse_results.out.results | collect | set { results }
    parse_results.out.features | collect | set { features }

    store_results(results, features, result_ctl, feature_ctl, result_post_load, feature_post_load)
    results | map { _r -> 'repeatmasker done' } | first | set { done }
    }
  emit: done
}

workflow {
  repeatmasker(channel.of('ready'))
}
