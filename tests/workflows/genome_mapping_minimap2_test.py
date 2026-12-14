# -*- coding: utf-8 -*-

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = (ROOT / "workflows" / "genome-mapping.nf").read_text()
CONFIG = (ROOT / "config" / "genome-mapping.config").read_text()


def process(name):
    return WORKFLOW.split(f"process {name} {{", 1)[1].split("\nprocess ", 1)[0]


def test_blat_and_minimap2_split_at_the_same_length():
    fetch = process("fetch_unmapped_sequences")
    assert "def blat_max = params.genome_mapping.blat.max_length" in fetch
    assert "seqkit seq -M ${blat_max} rnacentral.fasta > short.fasta" in fetch
    assert "seqkit seq -m ${blat_max + 1} rnacentral.fasta > long.fasta" in fetch
    assert re.search(r"blat\s*\{\s*//[^\n]*\n\s*max_length = 10000", CONFIG)


# seqkit shuffle exits 255 on an empty file, which a species with only long sequences produces
def test_shuffle_skipped_when_every_sequence_is_long():
    fetch = process("fetch_unmapped_sequences")
    guard = fetch.index("if [[ -s short.fasta ]]")
    assert (
        guard
        < fetch.index("seqkit shuffle --two-pass")
        < fetch.index("split-sequences")
        < fetch.index("    fi\n", guard)
    )


# SLURM kills arrive with no exit status, so a guard on exitStatus would never retry
def test_minimap2_retries_on_attempt_with_more_memory():
    mm2 = process("minimap2")
    assert "task.attempt" in re.search(r"errorStrategy[^\n]*", mm2).group(0)
    assert "exitStatus" not in mm2
    assert "* task.attempt" in re.search(r"memory[^\n]*", mm2).group(0)


def test_minimap2_hits_are_selected_and_loaded_with_blats():
    assert (
        "blat.out.hits | mix(minimap2.out.hits) | groupTuple | select_mapped_locations"
        in WORKFLOW
    )
    assert "blat.out.attempted | mix(minimap2.out.attempted) | collect" in WORKFLOW
