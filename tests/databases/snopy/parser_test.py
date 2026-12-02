# -*- coding: utf-8 -*-

from pathlib import Path

import pytest

from rnacentral_pipeline.databases.snopy.parser import parse

DATA = Path(__file__).parent / "data.json"


@pytest.fixture(scope="module")
def entries():
    with open(DATA) as handle:
        return {e.primary_id: e for e in parse(handle)}


def test_parses_every_record(entries):
    assert len(entries) == 4


def test_entry_fields(entries):
    e = entries["Aegilops_tauschii300000"]
    assert e.accession == "SNOPY:Aegilops_tauschii300000"
    assert e.database == "SNOPY"
    assert e.ncbi_tax_id == 37682
    assert e.rna_type == "SO:0000593"
    assert e.gene == "snoR77Y"
    assert e.description == "Aegilops tauschii small nucleolar RNA snoR77Y"
    assert e.sequence.startswith("AAGCCAATGATGATTAGC")
    assert len(e.sequence) == 74
    assert e.regions == []
    assert e.url.endswith("id=Aegilops_tauschii300000")
    assert e.note_data["text"] == [
        "Modification:C/D",
        "Target:18S rRNA",
        "Organisation:Intronic",
    ]


@pytest.mark.parametrize(
    "sno_id,rna_type",
    [
        ("Aegilops_tauschii300000", "SO:0000593"),
        ("Canis_familiaris300000", "SO:0000594"),
        ("Homo_sapiens300786", "SO:0000275"),
        ("Aegilops_tauschii300001", "SO:0000275"),
    ],
)
def test_box_type_sets_rna_type(entries, sno_id, rna_type):
    assert entries[sno_id].rna_type == rna_type


def test_renamed_species_uses_current_taxid(entries):
    assert entries["Canis_familiaris300000"].ncbi_tax_id == 9615


def test_empty_fields_are_left_out_of_notes(entries):
    assert entries["Canis_familiaris300000"].note_data["text"] == [
        "Modification:H/ACA",
        "Organisation:Mono",
    ]
