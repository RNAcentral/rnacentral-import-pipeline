# -*- coding: utf-8 -*-

import json
from unittest.mock import patch

import polars as pl

from rnacentral_pipeline.databases.expressionatlas import parser

SDRF = pl.DataFrame(
    {
        "exp_name": ["E-1"],
        "assay_name": ["a"],
        "feat_class": ["characteristic"],
        "feat_type": ["organism"],
        "feat_value": ["Homo sapiens"],
        "ontology": ["http://purl.obolibrary.org/obo/NCBITaxon_9606"],
    }
)

# LNCipedia, RefSeq and HGNC rows carry a symbol, not an Ensembl id
LOOKUP = (
    "urs_taxid,taxid,ea_taxid,gene,gene_name\n"
    "URS0000000001_9606,9606,9606,,MALAT1\n"
    "URS0000000002_9606,9606,9606,,Y_RNA\n"
    "URS0000000003_9606,9606,9606,ENSG3,\n"
)


def run(tmp_path, parse, name, content):
    exp = tmp_path / "E-1"
    exp.mkdir()
    data = exp / name
    data.write_text(content)
    lookup = tmp_path / "lookup.csv"
    lookup.write_text(LOOKUP)
    with patch(
        "rnacentral_pipeline.databases.expressionatlas.sdrf.parse_condensed_sdrf",
        return_value=SDRF,
    ):
        hits = parse(data, tmp_path / "sdrf.tsv", lookup)
    return sorted(hits.select("urs_taxid", "key", "gene").iter_rows())


def test_baseline_links_a_symbol_to_eas_gene_id(tmp_path):
    tpms = (
        "GeneID\tGene Name\tg1\n"
        "ENSG1\tMALAT1\t5,6,7\n"
        "ENSG2\tY_RNA\t5,6,7\n"
        "ENSG4\tY_RNA\t5,6,7\n"
        "ENSG3\tSNHG1\t5,6,7\n"
    )
    # Y_RNA names two EA genes, so it cannot say which one is ours
    assert run(tmp_path, parser.parse_baseline, "E-1-tpms.tsv", tpms) == [
        ("URS0000000001_9606", "MALAT1", "ENSG1"),
        ("URS0000000003_9606", "ENSG3", "ENSG3"),
    ]


def test_differential_links_a_symbol_to_eas_gene_id(tmp_path):
    analytics = (
        "Gene ID\tGene Name\tg1_g2.p-value\tg1_g2.log2foldchange\n"
        "ENSG1\tMALAT1\t0.01\t2\n"
    )
    assert run(tmp_path, parser.parse_differential, "E-1-analytics.tsv", analytics) == [
        ("URS0000000001_9606", "MALAT1", "ENSG1"),
    ]


def test_an_entry_matched_by_symbol_points_at_eas_gene(tmp_path):
    lookup = tmp_path / "lookup.csv"
    lookup.write_text(
        "urs_taxid,taxid,ea_taxid,gene,gene_name,external_id,gene_synonym,optional_id,description,seq_version,rna_type,seq\n"
        "URS0000000001_9606,9606,9606,,MALAT1,LNCIPEDIA:MALAT1:1,,,a lncRNA,1,SO:0001877,ACGU\n"
    )
    hits = tmp_path / "hits.ndjson"
    hit = {
        "urs_taxid": "URS0000000001_9606",
        "experiment": "E-1",
        "key": "MALAT1",
        "gene": "ENSG1",
    }
    hits.write_text(json.dumps(hit) + "\n")

    with patch(
        "rnacentral_pipeline.databases.helpers.phylogeny.phylogeny",
        return_value={
            "scientificName": "Homo sapiens",
            "commonName": "human",
            "lineage": "Homo sapiens",
        },
    ):
        entries = list(parser.parse(hits, lookup))

    assert [(e.primary_id, e.gene, e.url) for e in entries] == [
        ("EXPRESSIONATLAS:ENSG1", "ENSG1", "https://www.ebi.ac.uk/gxa/genes/ENSG1")
    ]
