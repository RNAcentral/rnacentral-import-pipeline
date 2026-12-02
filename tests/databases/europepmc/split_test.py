import polars as pl

from rnacentral_pipeline.databases.europepmc.stream import load_ids, split_ids


def test_split_merges_dedups_and_keeps_ids_together(tmp_path):
    (tmp_path / "ref_ids1.csv").write_text(
        '"PMID:1","A1"\n"PMID:1","A2"\n"PMID:2","A1"\n'
    )
    (tmp_path / "ref_ids2.csv").write_text("")
    pl.DataFrame(
        {"normalized_id": ["PMID:1", "PMID:3"], "accession": ["A1", "A3"]}
    ).write_parquet(tmp_path / "ref_ids3.parquet")
    out = tmp_path / "split"

    split_ids(sorted(tmp_path.glob("ref_ids*")), out, 2)

    chunks = sorted(out.iterdir())
    assert 1 <= len(chunks) <= 2
    loaded = [load_ids(c, 0) for c in chunks]
    # each id lands in exactly one chunk; duplicate row (PMID:1, A1) dropped
    assert sum(len(d) for d in loaded) == 3
    merged = {k: sorted(v) for d in loaded for k, v in d.items()}
    assert [sorted(v) for _, v in sorted(merged.items())] == [
        [["A1"], ["A2"]],
        [["A1"]],
        [["A3"]],
    ]


def test_split_with_no_ids_writes_nothing(tmp_path):
    (tmp_path / "ref_ids1.csv").write_text("")
    split_ids([tmp_path / "ref_ids1.csv"], tmp_path / "split", 4)
    assert list((tmp_path / "split").iterdir()) == []
