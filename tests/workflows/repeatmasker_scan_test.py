from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = (ROOT / "workflows" / "repeatmasker.nf").read_text()


def scan_command():
    body = WORKFLOW.split("process repeatmasker_scan {", 1)[1].split("\nprocess ", 1)[0]
    return next(
        line.strip()
        for line in body.splitlines()
        if line.strip().startswith("RepeatMasker ")
    )


# RepeatMasker 4.2.3 rejects -species root: its lineage check needs a name after "root;"
def test_scan_uses_its_own_library_not_species():
    command = scan_command()
    assert "-species" not in command
    assert "-lib library.hmm" in command


# 255 chunks failed on a Dfam model without GA; the library must go through hmm-with-ga
def test_library_drops_models_without_ga():
    body = WORKFLOW.split("process repeatmasker_scan {", 1)[1].split("\nprocess ", 1)[0]
    famdb = next(line for line in body.splitlines() if "famdb.py" in line)
    assert "| hmm-with-ga > library.hmm" in famdb
