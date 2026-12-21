#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include { slack_closure } from './workflows/utils/slack'
include { slack_message } from './workflows/utils/slack'

/* Copy the R2DT models out of the image so r2dt-scan.nf can bind them from the host.
   The image keeps them as data/<source>/cms; r2dt-scan.nf expects cms/<source>. */
process get_r2dt_data {
  container params.r2dt.container
  containerOptions "${params.r2dt_container}"

  input:
    val(data_dir)

  script:
  """
  rm -rf $data_dir/cms
  mkdir -p $data_dir/cms/rfam $data_dir/cms/crw $data_dir/cms/gtrnadb
  cp /rna/r2dt/data/rfam/cms/all.cm $data_dir/cms/rfam/
  cp /rna/r2dt/data/crw/all.cm $data_dir/cms/crw/
  cp /rna/r2dt/data/gtrnadb/cms/*.cm $data_dir/cms/gtrnadb/
  """
}

process get_dfam_data {
  container ''

  input:
    tuple val(data_dir), val(url)

  script:
  """
  mkdir -p $data_dir
  cd $data_dir
  base=\$(basename "$url")
  # Drop partitions from an older Dfam release; FamDB refuses mixed releases.
  find . -maxdepth 1 -name '*.h5' ! -name "\$base.*" -delete
  # Finished partitions are kept so a rerun resumes; four downloads at a time.
  for n in \$(seq 0 ${params.repeatmasker.dfam_partitions - 1}); do
    [ -s "\$base.\$n.h5" ] && continue
    while [ \$(jobs -r | wc -l) -ge 4 ]; do sleep 10; done
    (wget -q -O "\$base.\$n.h5.gz" "$url.\$n.h5.gz" && gunzip -c "\$base.\$n.h5.gz" > "\$base.\$n.h5.tmp" && mv "\$base.\$n.h5.tmp" "\$base.\$n.h5" && rm "\$base.\$n.h5.gz") &
  done
  wait
  for n in \$(seq 0 ${params.repeatmasker.dfam_partitions - 1}); do
    [ -s "\$base.\$n.h5" ] || { echo "Missing Dfam partition \$n" >&2; exit 1; }
  done
  """
}

workflow prepare_environment {
  main:
    channel.of("Starting environment preparation") | slack_message

    channel.of("$params.r2dt.cms_path/../")| get_r2dt_data
    channel.of([params.repeatmasker.dfam_path, params.repeatmasker.dfam_url]) | get_dfam_data
}

workflow {
  main:
    channel.of(params.get("start_message", "Starting...")) | slack_message
    prepare_environment()

  onComplete:
    try {
      def msg = workflow.success
        ? "Environment preparation completed"
        : "Environment preparation failed"
      slack_closure(msg)
    } catch (Exception e) {
      log.warn "Could not send Slack notification: ${e}"
    }
}
