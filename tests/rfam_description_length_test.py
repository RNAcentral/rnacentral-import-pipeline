import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


# Rfam families added 2026-12-15 (RF04476, RF04465, ...) have descriptions over 2000 characters
def test_load_rfam_models_description_is_text():
    sql = (ROOT / "files" / "schema" / "create_load.sql").read_text()
    body = re.search(r"TABLE load_rfam_models \((.*?)\);", sql, re.S).group(1)
    assert re.search(r"^\s*description text\b", body, re.M)
