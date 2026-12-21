import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NF_FILES = sorted(ROOT.glob("*.nf")) + sorted((ROOT / "workflows").rglob("*.nf"))
BIN_PATH = re.compile(r"Dir\}/bin/([A-Za-z0-9_.-]+)")


# RepeatMasker called bin/json2fasta.py after it was deleted, failing every find_sequences task
def test_bin_paths_in_workflows_exist():
    missing = [
        f"{nf.relative_to(ROOT)}: bin/{name}"
        for nf in NF_FILES
        for name in BIN_PATH.findall(nf.read_text())
        if not (ROOT / "bin" / name).exists()
    ]
    assert missing == []
