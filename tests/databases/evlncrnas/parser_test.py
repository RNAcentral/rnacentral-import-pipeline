# -*- coding: utf-8 -*-

import json
from pathlib import Path

import pandas as pd
import requests

from rnacentral_pipeline.databases.evlncrnas import parser


def test_can_parse_evlncrnas3_fixture(monkeypatch, tmp_path):
    fixture_dir = Path("data/evlncrnas")

    monkeypatch.setattr(
        parser,
        "handled_phylogeny",
        lambda species: {
            "Homo sapiens": 9606,
        }.get(species),
    )

    def enrich(frame):
        enriched = frame.copy()
        enriched["sequence"] = "ACGTACGTACGT"
        enriched["assembly_id"] = "GRCh38"
        enriched["chromosome"] = "11"
        enriched["region_start"] = 65497688
        enriched["region_stop"] = 65506516
        enriched["chain"] = "+"
        return enriched, enriched.iloc[0:0].copy()

    def fake_empty_matches(_frame, _dump):
        return pd.DataFrame(
            columns=[
                "ID",
                "external_id",
                "lookup_name",
                "urs",
                "taxid",
                "is_exact_match",
            ]
        )

    monkeypatch.setattr(parser, "get_ensembl_accessions", enrich)
    monkeypatch.setattr(parser, "get_ncbi_accessions", enrich)
    monkeypatch.setattr(parser, "get_db_matches", fake_empty_matches)
    monkeypatch.setattr(parser.lookup, "as_mapping", lambda *_args, **_kwargs: {})

    dump = tmp_path / "ev_lookup.csv"
    dump.write_text("urs,taxid,external_id\n", encoding="utf-8")

    entries = list(parser.parse(fixture_dir, (dump,), "postgres://ignored"))

    assert len(entries) == 1

    entry = entries[0]
    assert entry.primary_id == "EVLNCRNAS:EL3692"
    assert entry.accession == "EVLNCRNAS:EL3692"
    assert entry.ncbi_tax_id == 9606
    assert entry.database == "EVLNCRNAS"
    assert entry.sequence == "ACGTACGTACGT"
    assert entry.rna_type == "SO:0001463"
    assert (
        entry.url
        == "https://www.sdklab-biophysics-dzu.net/EVLncRNAs3/#/detail?id=EL3692"
    )
    assert entry.gene_synonyms == [
        "MALAT1",
        "HCN",
        "LINC00047",
        "NCRNA00047",
        "NEAT2",
        "PRO2853",
    ]
    assert sorted(ref.external_id for ref in entry.references) == [
        "31174563",
        "33235630",
    ]
    assert entry.note_data == {}
    assert json.loads(entry.note) == {
        "url": "https://www.sdklab-biophysics-dzu.net/EVLncRNAs3/#/detail?id=EL3692"
    }


def test_get_ncbi_accessions_treats_request_failure_as_missing(monkeypatch):
    frame = pd.DataFrame(
        [
            {
                "ID": "EL1",
                "NCBI accession": "NR_038842",
            }
        ]
    )

    def failing_get(*_args, **_kwargs):
        raise requests.ConnectionError("network is unreachable")

    monkeypatch.setattr(parser.requests, "get", failing_get)

    found, missing = parser.get_ncbi_accessions(frame)

    assert found.empty
    assert len(missing) == 1
    assert pd.isna(missing.iloc[0]["sequence"])


def test_get_ensembl_accessions_treats_request_failure_as_missing(monkeypatch):
    frame = pd.DataFrame(
        [
            {
                "Ensembl": "ENST000003",
            }
        ]
    )

    def failing_get(*_args, **_kwargs):
        raise requests.ConnectionError("network is unreachable")

    monkeypatch.setattr(parser.requests, "get", failing_get)

    found, missing = parser.get_ensembl_accessions(frame)

    assert found.empty
    assert len(missing) == 1
    assert pd.isna(missing.iloc[0]["sequence"])


# A genomic fetch of a gene id returned the whole gene with its introns as the RNA
def test_get_ensembl_accessions_takes_spliced_transcripts_and_not_genes(monkeypatch):
    def fake_get(url, **_kwargs):
        response = requests.Response()
        if "type=cdna" not in url:
            response.status_code = 200
            response._content = b">X.1 chromosome:GRCh38:1:1:9:1\nAAAintronCCC\n"
        elif "ENSG" in url:
            response.status_code = 400
        else:
            response.status_code = 200
            response._content = b">ENST1.1\nAAACCC\n"
        return response

    monkeypatch.setattr(parser.requests, "get", fake_get)
    frame = pd.DataFrame({"ID": ["EL1", "EL2"], "Ensembl": ["ENST1", "ENSG1"]})

    found, missing = parser.get_ensembl_accessions(frame)

    assert found[["ID", "sequence"]].values.tolist() == [["EL1", "AAACCC"]]
    assert missing["ID"].tolist() == ["EL2"]


# The lookup dump covers every species; loading all of it was killed at 16 GB in release 29
def test_db_matches_only_load_the_species_evlncrnas_names(tmp_path):
    import tracemalloc

    dump = tmp_path / "ev_lookup.csv"
    with dump.open("w") as out:
        out.write("urs,taxid,external_id\n")
        out.write("URS0000000001,9606,MALAT1|ENST1|NEAT2|\n")
        for i in range(200_000):
            out.write(f"URS{i:010X},562,gene{i}|ext{i}|syn{i}|opt{i}\n")
        # rnc_dump runs psql without -q, so its status line ends the file
        out.write("COPY 200001\n")
    frame = pd.DataFrame({"ID": ["EL1"], "taxid": [9606], "external_id": ["MALAT1"]})

    tracemalloc.start()
    matches = parser.get_db_matches(frame, dump)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()

    assert matches[["ID", "urs"]].values.tolist() == [["EL1", "URS0000000001"]]
    assert peak < 10_000_000
