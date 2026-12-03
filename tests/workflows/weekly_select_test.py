# -*- coding: utf-8 -*-

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = ROOT / "workflows" / "databases" / "select.nf"


# Only datamover nodes are guaranteed outside network access, which the checksum download needs.
def test_weekly_checksum_download_runs_on_a_datamover():
    text = WORKFLOW.read_text()
    body = text.split("process check_db_md5", 1)[1].split("process ", 1)[0]
    assert "queue 'datamover'" in body
