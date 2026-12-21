# -*- coding: utf-8 -*-

"""
Copyright [2009-2020] EMBL-European Bioinformatics Institute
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

import collections as coll
import csv
import logging
from pathlib import Path

import polars as pl

from rnacentral_pipeline import schemas
from rnacentral_pipeline.databases.europepmc import fetch
from rnacentral_pipeline.databases.helpers.publications import reference
from rnacentral_pipeline.output_format import is_parquet
from rnacentral_pipeline.parquet_writers import typed_parquet_writer
from rnacentral_pipeline.utils import read_table

from . import xml

LOGGER = logging.getLogger(__name__)


def split_ids(paths, out_dir, chunks):
    """
    Merge ref id files (headerless CSV or Parquet, id in the first column),
    drop duplicate rows and write up to ``chunks`` Parquet files to
    ``out_dir``. Rows are partitioned by id hash, so each id is looked up in
    only one chunk; empty partitions are not written.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    frames = [df for df in map(read_table, paths) if df.width]
    if not frames:
        return
    merged = pl.concat(frames).unique()
    merged = merged.with_columns(_part=pl.col("column_0").hash() % chunks)
    for i, part in enumerate(merged.partition_by("_part", include_key=False)):
        part.write_parquet(out / f"refs{i}.parquet")


def load_ids(path, column):
    data = coll.defaultdict(list)
    for row in read_table(path).fill_null("").iter_rows():
        key = reference(row[column])
        rest = [d for i, d in enumerate(row) if i != column]
        data[key].append(rest)
    return dict(data)


def fallback(data):
    for id_ref, rows in data.items():
        try:
            ref = fetch.lookup(id_ref)
            yield id_ref, ref, rows
        except (fetch.UnknownReference, fetch.TooManyPublications):
            pass


def lookup(ids, directory, column, allow_fallback=True, ignore_missing=False):
    data = load_ids(ids, column)
    not_found = dict(data)
    for ref in xml.parse_directory(directory):
        for possible_id in ref.id_references:
            if possible_id in data:
                yield ref, data[possible_id]
                del not_found[possible_id]
                if not not_found:
                    return

    if allow_fallback:
        for id_ref, ref, rows in fallback(dict(not_found)):
            yield ref, rows
            del not_found[id_ref]

    for id_ref, rows in not_found.items():
        LOGGER.warning("Failed to lookup: %s (%i entries)", id_ref, len(rows))
        if not ignore_missing:
            raise ValueError("Could not lookup %s" % id_ref)


def _stream_rows(writer, ids, directory, column, allow_fallback, ignore_missing):
    for ref, rows in lookup(
        ids,
        directory,
        column,
        allow_fallback=allow_fallback,
        ignore_missing=ignore_missing,
    ):
        for rest in rows:
            writer.writerows(ref.writeable(rest))


def write_lookup(
    ids, directory, output, column=0, allow_fallback=True, ignore_missing=False
):
    """
    Stream looked-up references to ``output``. ``output`` may be either a
    writable file handle (CSV path, legacy behaviour) or a filesystem path.
    The CSV vs Parquet choice is governed by the shared
    ``RNAC_OUTPUT_FORMAT`` switch (see
    :mod:`rnacentral_pipeline.output_format`).
    """
    if isinstance(output, (str, Path)):
        path = Path(output)
        if is_parquet():
            with typed_parquet_writer(path, schemas.REFERENCES) as writer:
                _stream_rows(
                    writer, ids, directory, column, allow_fallback, ignore_missing
                )
            return
        with path.open("w") as handle:
            writer = csv.writer(handle)
            _stream_rows(writer, ids, directory, column, allow_fallback, ignore_missing)
        return

    writer = csv.writer(output)
    _stream_rows(writer, ids, directory, column, allow_fallback, ignore_missing)
