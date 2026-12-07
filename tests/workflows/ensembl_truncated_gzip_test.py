# -*- coding: utf-8 -*-

import gzip
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ENSEMBL = (ROOT / "workflows" / "databases" / "ensembl.nf").read_text()


# IWGSC wheat's genes.embl.gz is cut off mid-stream; gzip failing under bash -e ended the weekly run
def test_a_truncated_gzip_is_skipped_not_fatal(tmp_path):
    body = ENSEMBL.split("process fetch_species_data {", 1)[1].split("\n}\n", 1)[0]
    script = body.split("genes.gff3.gz\n", 1)[1].split("zgrep", 1)[0]
    script = (
        script.replace("${species}", "wheat")
        .replace("${embl_path}", "genes.embl.gz")
        .replace("${embl_url}", "https://example.org/genes.embl.gz")
    )
    (tmp_path / "genes.embl.gz").write_bytes(gzip.compress(b"ID   x\n" * 1000)[:-20])
    tools = tmp_path / "tools"
    tools.mkdir()
    (tools / "embl-is-complete").write_text("#!/bin/sh\nexit 0\n")
    (tools / "embl-is-complete").chmod(0o755)
    env = dict(os.environ, PATH=f"{tools}{os.pathsep}{os.environ['PATH']}")

    # Nextflow runs task scripts with bash -ue
    run = subprocess.run(
        ["bash", "-ue", "-c", script],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
    )

    assert run.returncode == 0, run.stderr
    assert (tmp_path / "skipped.txt").exists()
    assert not (tmp_path / "wheat.dat").exists()
