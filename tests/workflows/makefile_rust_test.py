# -*- coding: utf-8 -*-

import os
import shutil
import stat
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BINARIES = ["json2fasta", "split-ena", "search-export", "ftp-export"]

# Like cargo, link each target/release binary to its copy in deps
FAKE_CARGO = """#!/bin/sh
mkdir -p target/release/deps
for b in %s; do
  [ -e target/release/deps/$b-1 ] || echo built > target/release/deps/$b-1
  [ -e target/release/$b ] || ln target/release/deps/$b-1 target/release/$b
done
""" % " ".join(BINARIES)


# The weekly run died in a second because a rebuilt binary is the same file as bin/'s copy
def test_make_rust_succeeds_on_a_second_build(tmp_path):
    if not shutil.which("make"):
        return
    shutil.copy(ROOT / "Makefile", tmp_path)
    shutil.copy(ROOT / ".python-version", tmp_path)
    (tmp_path / "bin").mkdir()
    tools = tmp_path / "tools"
    tools.mkdir()
    (tools / "cargo").write_text(FAKE_CARGO)
    (tools / "cargo").chmod(stat.S_IRWXU)
    env = dict(os.environ, PATH=f"{tools}{os.pathsep}{os.environ['PATH']}")

    for _ in range(2):
        run = subprocess.run(
            ["make", "rust"], cwd=tmp_path, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0, run.stderr

    assert all((tmp_path / "bin" / b).read_text() == "built\n" for b in BINARIES)
