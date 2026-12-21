#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include { export_coordinates } from './ftp/coordinates'
include { id_mapping } from './ftp/id-mapping'
include { ensembl_export } from './ftp/ensembl'
include { fasta_export } from './ftp/sequences'
include { rediportal } from './ftp/rediportal.nf'
include { active_sequences } from './active-sequences'
include { database_sequences } from './database-sequences'

include { slack_closure } from '../utils/slack'

process release_note {
  publishDir "${params.export.ftp.publish}/", mode: 'copy'

  input:
  path(template_file)

  output:
  path('release_notes.txt')

  script:
  """
  rnac ftp-export release-note ${template_file} ${params.release} release_notes.txt
  mkdir -p ${params.export.ftp.publish}/help-requests
  """
}

process md5 {
  publishDir "${params.export.ftp.publish}/md5/", mode: 'copy'
  container ''

  input:
  path(query)
  path('template.txt')

  output:
  path("example.txt")
  path("md5.tsv.gz")
  path("readme.txt")

  script:
  """
  psql -v ON_ERROR_STOP=1 -f "$query" "\$PGDATABASE" > md5.tsv
  head -10 md5.tsv > example.txt
  # Runs outside the container (container ''), where bgzip may not exist.
  gzip md5.tsv
  cat template.txt > readme.txt
  """
}

process rfam_annotations {
  cpus 4
  publishDir "${params.export.ftp.publish}/rfam/", mode: 'copy'

  input:
  path(query)
  path('template.txt')

  output:
  path('rfam_annotations.tsv.gz')
  path("example.txt")
  path("readme.txt")

  script:
  """
  psql -v ON_ERROR_STOP=1 -f "$query" "\$PGDATABASE" > rfam_annotations.tsv
  head rfam_annotations.tsv > example.txt
  bgzip -@ ${task.cpus} rfam_annotations.tsv
  cat template.txt > readme.txt
  """
}

process rfam_go_matches {
  cpus 4
  memory params.export.ftp.rfam.go_annotations.memory
  publishDir "${params.export.ftp.publish}/go_annotations/", mode: 'copy'

  input:
  path(query)
  path('template.txt')

  output:
  path("rnacentral_rfam_annotations.tsv.gz")
  path("example.txt")
  path("readme.txt")

  script:
  """
  psql -v ON_ERROR_STOP=1 -f "$query" "\$PGDATABASE" > raw_go.json
  rnac ftp-export rfam-go-annotations raw_go.json rnacentral_rfam_annotations.tsv
  head rnacentral_rfam_annotations.tsv > example.txt
  bgzip -@ ${task.cpus} rnacentral_rfam_annotations.tsv
  cat template.txt > readme.txt
  """
}

// One pass over the data writes the full GPI file and both subsets.
process gpi {
  cpus 4
  memory params.export.ftp.gpi.memory
  publishDir "${params.export.ftp.publish}/gpi/", mode: 'copy'

  input:
  path('template.txt')

  output:
  path("rnacentral*.gpi.gz")
  path("example.txt")
  path("readme.txt")

  script:
  """
  rnac ftp-export gpi rnacentral.gpi rnacentral.species.gpi rnacentral.reference_proteome.gpi
  head rnacentral.gpi > example.txt
  for f in rnacentral.gpi rnacentral.species.gpi rnacentral.reference_proteome.gpi; do
    bgzip -@ ${task.cpus} \$f
  done
  cat template.txt > readme.txt
  """
}

workflow ftp {
  take:
    _flag
    active_json
    database_dumps
  main:
    channel.fromPath('files/ftp-export/md5/md5.sql') | set { md5_query }
    channel.fromPath('files/ftp-export/md5/readme.txt') | set { md5_template }
    md5(md5_query, md5_template)

    channel.fromPath('files/ftp-export/release_note.txt') | release_note
    rfam_go_matches(
      channel.fromPath('files/ftp-export/go_annotations/rnacentral_rfam_annotations.sql'),
      channel.fromPath('files/ftp-export/go_annotations/readme.txt'),
    )

    channel.fromPath('files/ftp-export/rfam/rfam-annotations.sql') | set { rfam_annotation_query }
    channel.fromPath('files/ftp-export/rfam/readme.txt') | set { rfam_readme }
    rfam_annotations(rfam_annotation_query, rfam_readme)

    gpi(channel.fromPath('files/ftp-export/gpi/readme.txt'))
    id_mapping()
    export_coordinates()
    ensembl_export()
    fasta_export(active_json, database_dumps)
    rediportal()
  emit:
    done = md5.out[0]
      .mix(
        release_note.out,
        rfam_go_matches.out[0],
        rfam_annotations.out[0],
        gpi.out[0],
        id_mapping.out,
        export_coordinates.out,
        ensembl_export.out,
        fasta_export.out,
        rediportal.out
      )
}

workflow {
  main:
  ftp(channel.of('ready'), active_sequences(), database_sequences())

  // See analyze.nf: an onError section crashes on Nextflow 26.04.
  onComplete:
    try {
      def msg = workflow.success
        ? "FTP export workflow completed"
        : "FTP export workflow failed"
      slack_closure(msg)
    } catch (Exception e) {
      log.warn "Could not send Slack notification: ${e}"
    }
}
