# -*- coding: utf-8 -*-

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = ROOT / "workflows" / "databases" / "snodb.nf"


# /nfs/production is only mounted on datamover nodes; a cp anywhere else reads as a missing file.
def test_snodb_file_is_copied_on_a_datamover():
    text = WORKFLOW.read_text()
    body = text.split("params.databases.snodb.remote", 1)[0].rsplit("process ", 1)[1]
    assert "queue 'datamover'" in body
    assert "container ''" in body
