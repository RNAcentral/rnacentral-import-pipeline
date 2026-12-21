# -*- coding: utf-8 -*-

"""
Copyright [2009-2017] EMBL-European Bioinformatics Institute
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

import csv
import itertools as it
import operator as op
from pathlib import Path

import polars as pl

from rnacentral_pipeline import schemas
from rnacentral_pipeline.parquet_writers import row_writer
from rnacentral_pipeline.utils import read_table

from . import fetch


def merge_term_ids(paths) -> list[str]:
    """
    Merge term id files (headerless CSV, Parquet, or ``-`` for stdin; first
    column is the term id) into one sorted, de-duplicated list.
    """
    frames = [
        df.select(pl.first().alias("id")) for df in map(read_table, paths) if df.width
    ]
    if not frames:
        return []
    merged = pl.concat(frames).drop_nulls().unique().sort("id")
    return merged.get_column("id").to_list()


def process_term_files(paths, output):
    data = map(fetch.term, merge_term_ids(paths))
    data = map(op.methodcaller("writeables"), data)
    data = it.chain.from_iterable(data)
    with row_writer(
        Path(output),
        schemas.ONTOLOGY_TERMS,
        csv_options={"quoting": csv.QUOTE_ALL},
    ) as writer:
        writer.writerows(data)
