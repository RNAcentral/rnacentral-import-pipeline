# -*- coding: utf-8 -*-

"""
Copyright [2009-2026] EMBL-European Bioinformatics Institute
Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at
http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
"""

import logging
import sys

import click

from rnacentral_pipeline.cli import (
    circatlas,
    circpedia,
    context,
    cpat,
    crw,
    ena,
    ensembl,
    europepmc,
    evlncrnas,
    five_s_rrnadb,
    flybase,
    ftp_export,
    genecards_suite,
    genes,
    genome_mapping,
    gtrnadb,
    hgnc,
    huggingface,
    intact,
    japonicusdb,
    lncbase,
    lncbook,
    lncipedia,
    manifest,
    mgi,
    mgnify,
    mirbase,
    mirgenedb,
    mirtrondb,
    misc,
    modomics,
    ncbi,
    noncode,
    notify,
    ols,
    pdb,
    pirbase,
    plncdb,
    pombase,
    precompute,
    psicquic,
    qa,
    quickgo,
    r2dt,
    rediportal,
    refseq,
    regulondb,
    release,
    repeatmasker,
    rfam,
    rgd,
    ribocentre,
    ribovision,
    sankey,
    scan_imports,
    search_export,
    sgd,
    silva,
    snodb,
    snopy,
    snorna_database,
    stopfree,
    tarbase,
    tcode,
    zfin,
    zwd,
)
from rnacentral_pipeline.databases.expressionatlas import cli as expressionatlas
from rnacentral_pipeline.databases.tmrna import cli as tmrna


@click.group()
@click.option(
    "--log-level",
    default="warn",
    type=click.Choice(
        ["critical", "error", "warn", "info", "debug"], case_sensitive=False
    ),
)
def cli(log_level):
    """
    This script contains commands for dealing with the RNAcentral import
    pipeline. This handles individual python parts, and the overall pipeline is
    coordinated by nextflow.
    """
    # setLevel alone left the root logger without a handler, so logging.lastResort
    # served every record and silently dropped everything below warning. Nextflow
    # splits stdout/stderr into separate .command files, and release progress
    # belongs with the psql output it brackets in .command.out, not .command.err.
    logging.basicConfig(level=getattr(logging, log_level.upper()), stream=sys.stdout)


cli.add_command(circatlas.cli)
cli.add_command(circpedia.cli)
cli.add_command(context.cli)
cli.add_command(cpat.cli)
cli.add_command(crw.cli)
cli.add_command(ena.cli)
cli.add_command(ensembl.cli)
cli.add_command(europepmc.cli)
cli.add_command(evlncrnas.cli)
cli.add_command(expressionatlas.cli)
cli.add_command(five_s_rrnadb.cli)
cli.add_command(flybase.cli)
cli.add_command(ftp_export.cli)
cli.add_command(genecards_suite.cli)
cli.add_command(genes.cli)
cli.add_command(genome_mapping.cli)
cli.add_command(gtrnadb.cli)
cli.add_command(hgnc.cli)
cli.add_command(huggingface.cli)
cli.add_command(intact.cli)
cli.add_command(japonicusdb.cli)
cli.add_command(lncbase.cli)
cli.add_command(lncbook.cli)
cli.add_command(lncipedia.cli)
cli.add_command(manifest.cli)
cli.add_command(mgi.cli)
cli.add_command(mgnify.cli)
cli.add_command(mirbase.cli)
cli.add_command(mirgenedb.cli)
cli.add_command(mirtrondb.cli)
cli.add_command(modomics.cli)
cli.add_command(misc.crs_data)
cli.add_command(misc.find_upi_ranges)
cli.add_command(misc.validate_pgloader)
cli.add_command(ncbi.cli)
cli.add_command(noncode.cli)
cli.add_command(notify.cli)
cli.add_command(ols.cli)
cli.add_command(pdb.cli)
cli.add_command(pirbase.cli)
cli.add_command(plncdb.cli)
cli.add_command(pombase.cli)
cli.add_command(psicquic.cli)
cli.add_command(precompute.cli)
cli.add_command(qa.cli)
cli.add_command(quickgo.cli)
cli.add_command(r2dt.cli)
cli.add_command(rediportal.cli)
cli.add_command(refseq.cli)
cli.add_command(regulondb.cli)
cli.add_command(release.cli)
cli.add_command(rgd.cli)
cli.add_command(repeatmasker.cli)
cli.add_command(rfam.cli)
cli.add_command(ribovision.cli)
cli.add_command(ribocentre.cli)
cli.add_command(sankey.cli)
cli.add_command(scan_imports.cli)
cli.add_command(search_export.cli)
cli.add_command(sgd.cli)
cli.add_command(silva.cli)
cli.add_command(snodb.cli)
cli.add_command(snopy.cli)
cli.add_command(snorna_database.cli)
cli.add_command(stopfree.cli)
cli.add_command(tarbase.cli)
cli.add_command(tcode.cli)
cli.add_command(zfin.cli)
cli.add_command(zwd.cli)
cli.add_command(tmrna.cli)
