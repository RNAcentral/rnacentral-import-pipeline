# -*- coding: utf-8 -*-

import io

import pytest
from click.testing import CliRunner

from rnacentral_pipeline.cli import genome_mapping as cli
from rnacentral_pipeline.rnacentral.genome_mapping import blat, minimap2

# minimap2 -x splice:hq -c output for transcripts planted in a random genome with known exons
PAF = """\
URS_PLUS_9606\t15000\t0\t15000\t+\tchr1\t300000\t50000\t71000\t15000\t15000\t60\tNM:i:0\tms:i:15000\tAS:i:14946\tnn:i:0\tts:A:+\ttp:A:P\tcm:i:5060\ts1:i:14969\ts2:i:0\tde:f:0\trl:i:0\tcg:Z:6000M3000N5000M3000N4000M
URS_MINUS_9606\t13000\t0\t13000\t-\tchr2\t300000\t100000\t115500\t13000\t13000\t60\tNM:i:0\tms:i:13000\tAS:i:12973\tnn:i:0\tts:A:-\ttp:A:P\tcm:i:4421\ts1:i:12981\ts2:i:0\tde:f:0\trl:i:0\tcg:Z:7000M2500N6000M
URS_UNSPLICED_9606\t12000\t0\t12000\t+\tchr1\t300000\t200000\t212000\t12000\t12000\t60\tNM:i:0\tms:i:12000\tAS:i:12000\tnn:i:0\ttp:A:P\tcm:i:4065\ts1:i:11994\ts2:i:0\tde:f:0\trl:i:0\tcg:Z:12000M
"""

INDEL = "URS_INDEL_9606\t1000\t0\t1000\t+\tchr1\t300000\t5000\t6003\t990\t1005\t60\ttp:A:P\tcg:Z:400M2I300M5D298M"


def hits(paf):
    psl = io.StringIO()
    minimap2.write_psl(io.StringIO(paf), psl)
    psl.seek(0)
    return {hit.upi: hit for hit in blat.parse_psl("TEST", psl)}


def exons(hit):
    return [(e.start, e.stop) for e in hit.region.exons]


def test_spliced_hits_keep_their_planted_exons():
    found = hits(PAF)
    assert exons(found["URS_PLUS_9606"]) == [
        (50000, 56000),
        (59000, 64000),
        (67000, 71000),
    ]
    assert exons(found["URS_MINUS_9606"]) == [(100000, 107000), (109500, 115500)]
    assert found["URS_MINUS_9606"].region.strand.display_string() == "-"
    assert exons(found["URS_UNSPLICED_9606"]) == [(200000, 212000)]


def test_exact_hits_pass_blat_selection():
    selected = list(blat.select_hits(hits(PAF).values(), sort=True))
    assert sorted(h.upi for h in selected) == [
        "URS_MINUS_9606",
        "URS_PLUS_9606",
        "URS_UNSPLICED_9606",
    ]
    assert all(h.coverage == 1.0 and h.identity == 100.0 for h in selected)


def test_indels_and_mismatches_become_psl_counts():
    psl = minimap2.paf_to_psl(INDEL.split("\t"))
    assert psl[:8] == [990, 8, 0, 0, 1, 2, 1, 5]
    assert psl[17:] == [3, "400,300,298,", "0,402,702,", "5000,5400,5705,"]


def test_paf_without_cigar_is_refused():
    with pytest.raises(ValueError):
        minimap2.paf_to_psl(INDEL.replace("\tcg:Z:400M2I300M5D298M", "").split("\t"))


def test_cli_converts_paf():
    result = CliRunner().invoke(cli.cli, ["paf-to-psl", "-", "-"], input=PAF)
    assert result.exit_code == 0, result.output
    assert [line.split("\t")[9] for line in result.output.splitlines()] == [
        "URS_PLUS_9606",
        "URS_MINUS_9606",
        "URS_UNSPLICED_9606",
    ]


def piece(name, q_start, q_end, strand, t_start, t_end, cigar, q_size=10000):
    matches = q_end - q_start
    return f"{name}\t{q_size}\t{q_start}\t{q_end}\t{strand}\tchr1\t900000\t{t_start}\t{t_end}\t{matches}\t{matches}\t60\ttp:A:P\tcg:Z:{cigar}\n"


def test_pieces_split_by_a_query_insertion_are_joined():
    paf = piece("URS_SPLIT_9606", 0, 6000, "+", 10000, 17000, "3000M1000N3000M")
    paf += piece("URS_SPLIT_9606", 6500, 10000, "+", 20000, 23500, "3500M")
    found = hits(paf)["URS_SPLIT_9606"]
    assert exons(found) == [(10000, 13000), (14000, 17000), (20000, 23500)]
    assert list(blat.select_hits([found], sort=True)) == [found]


def test_overlapping_minus_strand_pieces_are_trimmed_and_joined():
    paf = piece("URS_OVERLAP_9606", 4000, 10000, "-", 50000, 56000, "6000M")
    paf += piece("URS_OVERLAP_9606", 0, 4200, "-", 60000, 64200, "4200M")
    found = hits(paf)["URS_OVERLAP_9606"]
    assert exons(found) == [(50000, 56000), (60200, 64200)]
    assert found.coverage == 1.0 and found.matches == 10000


def test_pieces_too_far_apart_stay_separate():
    paf = piece("URS_FAR_9606", 0, 6000, "+", 10000, 16000, "6000M")
    paf += piece("URS_FAR_9606", 6000, 10000, "+", 500000, 504000, "4000M")
    psl = io.StringIO()
    minimap2.write_psl(io.StringIO(paf), psl)
    assert len(psl.getvalue().splitlines()) == 2
