# -*- coding: utf-8 -*-

import os
import stat
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = (ROOT / "weekly-update" / "run.sh.example").read_text()

# Like nextflow, refuse to clean a folder with no run history
FAKE_NEXTFLOW = """#!/bin/sh
[ -s .nextflow/history ] || { echo 'It looks like no pipeline was executed in this folder'; exit 1; }
"""


# A fresh weekly-run clone has no history, and set -e ended the job at the clean
def test_clean_does_not_stop_a_first_run(tmp_path):
    line = next(l for l in RUN.splitlines() if "clean -f" in l)
    tools = tmp_path / "tools"
    tools.mkdir()
    (tools / "nextflow").write_text(FAKE_NEXTFLOW)
    (tools / "nextflow").chmod(stat.S_IRWXU)
    env = dict(os.environ, PATH=f"{tools}{os.pathsep}{os.environ['PATH']}")

    run = subprocess.run(
        ["bash", "-euo", "pipefail", "-c", f'NF="nextflow"\n{line}'],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
    )

    assert run.returncode == 0, run.stdout
