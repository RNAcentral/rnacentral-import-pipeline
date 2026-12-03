#!/usr/bin/env bash
#SBATCH -o weekly_run.out
#SBATCH -e weekly_run.err
#SBATCH --mem=20G
#SBATCH -p long
# Codon's maximum: the whole chain (import, analyze, precompute, export) runs in this one job
#SBATCH --time=6-00:00:00
#SBATCH -D /hps/nobackup/agb/rnacentral/weekly-run
#SBATCH -J "Weekly import"

set -euo pipefail
IFS=$'\n\t'

export NXF_OPTS='-Dnxf.pool.type=sync -Dnxf.pool.maxThreads=10000'

[ -d work/tmp ] || mkdir -p work/tmp
[ ! -e local.config ] || rm local.config

when=$(date +'%Y-%m-%d')


ln -s weekly-update/update.config local.config

make rust

NF="nextflow"

# Clean up previous run by nextflow
$NF clean -f

rm -f .nextflow.log

## Run new DB selection workflow - selects DBs based on file changes from remotes
rm -f db_selection.config latest_md5s.csv && touch db_selection.config

$NF -quiet run -profile prod,slurm select_databases.nf --import_selection_remotes=weekly-update/weekly_db_remotes

$NF -quiet run -with-report "$when-setup.html" -profile prod,slurm --use_datamover prepare-environment.nf
$NF -quiet run -with-report "$when-import.html" -profile prod,slurm import-data.nf
$NF -quiet run -with-report "$when-analyze.html" -profile prod,slurm analyze.nf
$NF -quiet run -with-report "$when-precompute.html" -profile prod,slurm precompute.nf

$NF -quiet run -profile prod,slurm report.nf

$NF -quiet run -with-report "$when-search.html" -profile prod,slurm export.nf


# Zip up reports and email them to me
tar -cjf reports.tar.bz2 *.html
rm *.html
mail -a reports.tar.bz2 -s "Weekly workflow completion reports" begley@ebi.ac.uk < .nextflow.log
