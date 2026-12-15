from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOCKERFILE = (ROOT / "containers" / "repeatmasker" / "Dockerfile").read_text()


# Without ps, Nextflow's trace wrapper exits 1 before RepeatMasker starts
def test_repeatmasker_image_has_ps():
    final_stage = DOCKERFILE.rsplit("\nFROM ", 1)[1]
    assert "procps" in final_stage
