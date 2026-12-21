# -*- coding: utf-8 -*-

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ENSEMBL = (ROOT / "workflows" / "databases" / "ensembl.nf").read_text()
CODING = (ROOT / "workflows" / "databases" / "ensembl_mrna.nf").read_text()


def process(text, name):
    return text.split(f"process {name} {{", 1)[1].split("\n}\n", 1)[0]


# A skip that leaves no trace marks the geneset up to date and retires its xrefs
def test_every_fetch_skip_records_the_geneset():
    body = process(ENSEMBL, "fetch_species_data")
    skips = body.count("exit 0")
    assert skips == 2
    assert body.count("> skipped.txt") == skips
    assert "path('skipped.txt'), optional: true, emit: skipped" in body


def test_the_delta_diff_sees_the_skips_and_owns_sources_csv():
    for text, diff, source_diff in [
        (ENSEMBL, "ensembl_delta_diff", "ensembl_source_diff"),
        (CODING, "coding_delta_diff", "coding_source_diff"),
    ]:
        body = process(text, diff)
        assert "--skipped" in body and "--sources-out sources.csv" in body
        assert "path('sources.csv'), emit: sources" in body
        tail = text.split("\nworkflow ", 1)[1]
        loaded = tail.split("| mix(", 1)[1].split(")", 1)[0]
        assert f"{diff}.out.sources" in loaded
        assert f"{source_diff}.out.sources" not in loaded
        assert f"{source_diff}.out.sources, skipped)" in tail
        assert "fetch_species_data.out.skipped" in tail
