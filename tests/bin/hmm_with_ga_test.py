import subprocess
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin" / "hmm-with-ga"
WITH_GA = "HMMER3/f [3.1b2 | February 2015]\nNAME  L1-1_rCom#LINE/L1\nGA    14.50;\nTC    31.62;\nHMM   A C G T\n//\n"
WITHOUT_GA = (
    "HMMER3/f [3.1b2 | February 2015]\nNAME  Naiad_Mgal#PLE/Naiad\nHMM   A C G T\n//\n"
)


def run(text):
    return subprocess.run([str(BIN)], input=text, capture_output=True, text=True)


# Dfam ships Naiad_Mgal without GA, and nhmmscan --cut_ga then failed every chunk of its taxon
def test_drops_models_without_ga():
    result = run(WITH_GA + WITHOUT_GA + WITH_GA)
    assert result.returncode == 0
    assert result.stdout == WITH_GA + WITH_GA
    assert "dropped 1" in result.stderr


def test_keeps_a_library_that_is_all_ga():
    result = run(WITH_GA)
    assert result.stdout == WITH_GA
    assert result.stderr == ""
