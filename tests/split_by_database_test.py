import importlib.util
import io
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / "bin" / "split-by-database.py"
SPEC = importlib.util.spec_from_file_location("split_by_database", PATH)
sbd = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(sbd)


def run(tmp_path, dump):
    sbd.split(io.StringIO(dump), tmp_path / "dumps")
    return {p.stem: p.read_text() for p in sorted((tmp_path / "dumps").iterdir())}


@pytest.mark.utils
def test_rows_go_to_every_listed_dbid_in_input_order(tmp_path):
    got = run(tmp_path, "1,25\t{a}\n4\t{b}\n1\t{c}\n25,1\t{d}\n")
    assert got == {
        "1": "{a}\n{c}\n{d}\n",
        "25": "{a}\n{d}\n",
        "4": "{b}\n",
    }


@pytest.mark.utils
def test_json_passes_through_unchanged(tmp_path):
    # COPY text format doubles backslashes; json2fasta undoes that downstream.
    line = '{"id" : "URS1_9606", "description" : "a\\\\b", "sequence" : "AC"}\n'
    assert run(tmp_path, "1\t" + line)["1"] == line


@pytest.mark.utils
@pytest.mark.parametrize(
    "dump",
    ['{"id" : "URS1_9606"}\n', "\\N\t{a}\n", "1,ENA\t{a}\n"],
)
def test_rejects_malformed_lines(tmp_path, dump):
    with pytest.raises(SystemExit):
        run(tmp_path, dump)
