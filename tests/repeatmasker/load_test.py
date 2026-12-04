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

load-parquet inserts parquet columns into the staging table by name, and the
csv path loads the same tables through the ctl. Pin the parquet schemas, the
ctls and create_load.sql to one another so neither load path drifts.
"""

import re
from pathlib import Path

import pyarrow.parquet as pq
import pytest

from rnacentral_pipeline import schemas
from rnacentral_pipeline.repeatmasker import data

ROOT = Path(__file__).resolve().parents[2]
CREATE_LOAD = (ROOT / "files" / "schema" / "create_load.sql").read_text()

CASES = [
    ("REPEATMASKER_RESULTS", "repeatmasker.ctl", "load_repeatmasker"),
    ("REPEATMASKER_FEATURES", "features.ctl", "load_repeatmasker_features"),
]


def ctl_target_columns(name):
    text = (ROOT / "files" / "repeatmasker" / name).read_text()
    body = re.search(r"TARGET COLUMNS\s*\((.*?)\)", text, re.S)
    return [c.strip() for c in body.group(1).split(",") if c.strip()]


def ctl_load_table(name):
    text = (ROOT / "files" / "repeatmasker" / name).read_text()
    return re.search(r"INTO\s+\{\{PGDATABASE\}\}\?(\w+)", text).group(1)


def create_load_columns(table):
    body = re.search(rf"CREATE UNLOGGED TABLE {table} \((.*?)\n\);", CREATE_LOAD, re.S)
    assert body, f"{table} not in create_load.sql"
    return [line.strip().split()[0] for line in body.group(1).strip().splitlines()]


@pytest.mark.parametrize("schema_name,ctl,table", CASES)
def test_schema_ctl_and_load_table_agree(schema_name, ctl, table):
    schema = getattr(schemas, schema_name)
    assert ctl_load_table(ctl) == table
    assert list(schema.names) == ctl_target_columns(ctl)
    assert list(schema.names) == create_load_columns(table)


def test_parquet_writer_round_trips(tmp_path):
    region = data.RepeatRegion(
        urs_taxid="URS0000000001_9606",
        start=10,
        stop=210,
        repeat_name="AluY",
        repeat_class="SINE/Alu",
        strand="+",
        divergence=12.3,
        score=463,
    )
    result = data.RepeatmaskerResult.build("URS0000000001_9606", 350, [region])
    empty = data.RepeatmaskerResult.build("URS0000000002_9606", 100, [])

    with data.parquet_writer(tmp_path) as wtr:
        wtr.write([(result, [region]), (empty, [])])

    results = pq.read_table(tmp_path / "results.parquet").to_pylist()
    assert results == [
        {
            "urs_taxid": "URS0000000001_9606",
            "has_repeats": True,
            "repeat_coverage": round(200 / 350, 4),
            "repeat_count": 1,
        },
        {
            "urs_taxid": "URS0000000002_9606",
            "has_repeats": False,
            "repeat_coverage": 0.0,
            "repeat_count": 0,
        },
    ]

    features = pq.read_table(tmp_path / "features.parquet").to_pylist()
    assert [
        (f["urs"], f["taxid"], f["start_index"], f["stop_index"]) for f in features
    ] == [("URS0000000001", 9606, 10, 210)]
