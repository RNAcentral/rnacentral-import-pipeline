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

from pathlib import Path

import click

from rnacentral_pipeline.output_format import format_option, is_parquet
from rnacentral_pipeline.repeatmasker import data as repeatmasker_data
from rnacentral_pipeline.repeatmasker import parser, taxa
from rnacentral_pipeline.repeatmasker.data import RepeatmaskerWriter
from rnacentral_pipeline.writers import build


@click.group("repeatmasker")
def cli():
    """
    Commands for parsing RepeatMasker output.
    """
    pass


@cli.command("parse")
@click.argument("sequences", type=click.Path())
@click.argument("repeatmasker_out", type=click.Path())
@click.argument("output", type=click.Path())
@format_option
def parse(sequences, repeatmasker_out, output):
    """
    Parse a RepeatMasker .out file against the scanned SEQUENCES FASTA, writing
    results (per-URS presence) and features (per-region coordinates) as csv or
    parquet.
    """
    data = parser.parse(Path(sequences), Path(repeatmasker_out))
    out_path = Path(output)
    if is_parquet():
        opener = repeatmasker_data.parquet_writer(out_path)
    else:
        opener = build(RepeatmaskerWriter, out_path)
    with opener as wtr:
        wtr.write(data)


@cli.command("map-taxa")
@click.argument("taxonomy", type=click.Path())
@click.argument("dfam_tree", type=click.Path())
@click.argument("output", type=click.Path())
def map_taxa(taxonomy, dfam_tree, output):
    """Map each TAXONOMY taxid to its deepest self-or-ancestor in DFAM_TREE."""
    taxa.write_map(Path(taxonomy), Path(dfam_tree), Path(output))


@cli.command("split")
@click.argument("raw", type=click.Path())
@click.argument("mapping", type=click.Path())
@click.argument("chunk_size", type=int)
@click.argument("output", type=click.Path())
def split(raw, mapping, chunk_size, output):
    """Split RAW query results into per-Dfam-taxon FASTA files of CHUNK_SIZE sequences."""
    taxa.split(Path(raw), Path(mapping), chunk_size, Path(output))
