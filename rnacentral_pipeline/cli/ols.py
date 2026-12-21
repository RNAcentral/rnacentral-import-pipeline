# -*- coding: utf-8 -*-

"""
Copyright [2009-2018] EMBL-European Bioinformatics Institute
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

from pathlib import Path

import click

from rnacentral_pipeline.databases.ols import helpers as ols
from rnacentral_pipeline.output_format import format_option


@click.group("ols")
def cli():
    """
    Entry point for fetching ontology data.
    """
    pass


@cli.command("lookup-terms")
@click.argument("terms", nargs=-1, required=True)
@click.argument("output", type=click.Path())
@format_option
def ontologies_lookup_terms(terms, output):
    """
    Look up every distinct term id in TERMS (headerless CSV, Parquet or -)
    and write their OLS metadata to OUTPUT.
    """
    ols.process_term_files(terms, Path(output))
