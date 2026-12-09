# -*- coding: utf-8 -*-

"""
Copyright [2009-2018] EMBL-European Bioinformatics Institute
Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at
http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
"""

import attr
import pytest

from rnacentral_pipeline.rnacentral.precompute.data import context as ctx
from rnacentral_pipeline.rnacentral.precompute.qa import status as qa

from .. import helpers

pytestmark = pytest.mark.db


@pytest.mark.parametrize(
    "rna_id,rna_type,flag",
    [  # pylint: disable=no-member
        ("URS0000400378_30527", "tRNA", False),
        ("URS000058E89C_39432", "rRNA", False),
        ("URS00001617C4_484019", "tRNA", False),
        ("URS0000000037_859192", "rRNA", True),
        ("URS00009F92C9_358574", "rRNA", False),
        ("URS0000010837_7227", "misc_RNA", True),
    ],
)
def test_can_detect_possible_contamination(rna_id, rna_type, flag):
    context, sequence = helpers.load_data(rna_id)
    assert (
        qa.status(context, sequence, rna_type).possible_contamination.has_issue == flag
    )


@pytest.mark.parametrize(
    "rna_id,rna_type,flag",
    [  # pylint: disable=no-member
        ("URS0000400378_30527", "tRNA", False),
        ("URS000058E89C_39432", "rRNA", False),
        ("URS00001617C4_484019", "tRNA", False),
        ("URS0000866382_511983", "tRNA", False),
        ("URS000099C38D_77133", "rRNA", True),
        ("URS00009ED984_77133", "rRNA", True),
        ("URS00009F92C9_358574", "rRNA", True),
        ("URS0000A254A0_198431", "rRNA", True),
        ("URS00001C018D_77133", "rRNA", True),
        ("URS0000010837_7227", "misc_RNA", True),
    ],
)
def test_can_detect_incomplete_sequence(rna_id, rna_type, flag):
    context, sequence = helpers.load_data(rna_id)
    assert qa.status(context, sequence, rna_type).incomplete_sequence.has_issue == flag


@pytest.mark.parametrize(
    "rna_id,rna_type,flag",
    [  # pylint: disable=no-member
        ("URS0000400378_30527", "tRNA", False),
        ("URS000058E89C_39432", "rRNA", False),
        ("URS00001617C4_484019", "tRNA", False),
        ("URS0000866382_1000416", "tRNA", True),
        ("URS00009ED984_77133", "rRNA", False),
        ("URS0000A80D0E_60711", "rRNA", True),
        ("URS0000BB3C76_486071", "rRNA", True),
    ],
)
def test_can_detect_missing_rfam_match(rna_id, rna_type, flag):
    context, sequence = helpers.load_data(rna_id)
    assert qa.status(context, sequence, rna_type).missing_rfam_match.has_issue == flag


@pytest.mark.skip
@pytest.mark.parametrize(
    "rna_id,rna_type,flag",
    [  # pylint: disable=no-member
        ("URS00009ED984_77133", "rRNA", False),
        ("URS0000A80D0E_60711", "rRNA", False),
        ("URS0000A85A32_10090", "miRNA", True),
        ("URS0000BA5588_9606", "precursor_RNA", True),
    ],
)
def test_can_detect_problems_with_mismatched_rna_types(rna_id, rna_type, flag):
    context, sequence = helpers.load_data(rna_id)
    assert qa.status(context, sequence, rna_type).mismatching_rna_type == flag


@pytest.mark.parametrize(
    "rna_id,rna_type,messages",
    [  # pylint: disable=no-member
        (
            "URS00002C6CD1_6239",
            "rRNA",
            [
                (
                    "This <i>Caenorhabditis elegans</i> sequence matches a Bacteria "
                    'Rfam model (<a href="http://rfam.org/family/RF00177">SSU_rRNA_bacteria</a>). '
                    '<a href="/help/qc">Learn more &rarr;</a>'
                ),
            ],
        ),
        (
            "URS00007D23E5_6239",
            "tRNA",
            [
                (
                    "No match to a tRNA Rfam model "
                    '(<a href="http://rfam.org/family/RF00005">RF00005</a>,'
                    ' <a href="http://rfam.org/family/RF01852">RF01852</a>)'
                )
            ],
        ),
        (
            "URS0000922E4C_6239",
            "rRNA",
            [
                (
                    'Potential <a href="http://rfam.org/family/RF02543">Eukaryotic '
                    "large subunit ribosomal RNA</a> fragment"
                )
            ],
        ),
    ],
)
def test_can_add_messages(rna_id, rna_type, messages):
    context, sequence = helpers.load_data(rna_id)
    assert qa.status(context, sequence, rna_type).messages() == messages


def test_mrna_only_sequences_are_not_qa_checked():
    from .. import builders

    hit = builders.rfam_hit(
        "RF00177", "SO:0000650", sequence_completeness=0.3, model_domain="Bacteria"
    )
    mrna = builders.sequence(
        accessions=[builders.accession("ENSEMBL_CODING", "SO:0000234")],
        rfam_hits=[hit],
    )
    status = qa.status(builders.context(), mrna, "ncRNA")
    fields = attr.fields(type(status))
    assert [getattr(status, f.name).has_issue for f in fields] == [False] * 4 + [
        None
    ] * 3
    assert not status.has_issue

    shared = builders.sequence(
        accessions=[
            builders.accession("ENSEMBL_CODING", "SO:0000234"),
            builders.accession("ENA", "SO:0000234"),
        ],
        rfam_hits=[hit],
    )
    assert qa.status(
        builders.context(), shared, "ncRNA"
    ).possible_contamination.has_issue


def test_sequences_without_active_accessions_are_still_qa_checked():
    from .. import builders

    hit = builders.rfam_hit(
        "RF00177", "SO:0000650", sequence_completeness=0.3, model_domain="Bacteria"
    )
    retired = builders.sequence(accessions=[], rfam_hits=[hit])
    status = qa.status(builders.context(), retired, "rRNA")
    assert status.incomplete_sequence.has_issue is not None


def test_repetitive_region_is_ok_without_a_repeatmasker_result():
    # The column is NOT NULL in the QA table, so no result must not be null.
    from .. import builders

    status = qa.status(builders.context(), builders.sequence(), "rRNA")
    assert status.from_repetitive_region.has_issue is False


def test_repetitive_region_flags_a_repeatmasker_hit():
    from .. import builders

    status = qa.status(builders.context(), builders.sequence(from_repeat=True), "rRNA")
    assert status.from_repetitive_region.has_issue is True


@pytest.mark.parametrize("database", ["SGD_CODING", "ENA_CODING", "REGULONDB"])
def test_coding_only_mrnas_are_not_qa_checked(database):
    from .. import builders

    mrna = builders.sequence(accessions=[builders.accession(database, "SO:0000234")])
    status = qa.status(builders.context(), mrna, "ncRNA")
    assert not any(getattr(status, f.name).has_issue for f in attr.fields(type(status)))


def test_unchecked_coding_sequences_can_be_written(tmp_path):
    # Release-29 process_range died on every range: "Cannot interpret '' as bool".
    from rnacentral_pipeline import schemas
    from rnacentral_pipeline.parquet_writers import typed_parquet_writer

    from .. import builders

    mrna = builders.sequence(
        accessions=[builders.accession("ENSEMBL_CODING", "SO:0000234")]
    )
    status = qa.status(builders.context(), mrna, "ncRNA")
    with typed_parquet_writer(tmp_path / "qa.parquet", schemas.PRECOMPUTE_QA) as out:
        out.writerow(status.writeable("URS0000000001", 9606))


def test_utrs_from_a_coding_database_are_qa_checked():
    from .. import builders

    hit = builders.rfam_hit(
        "RF00177", "SO:0000650", sequence_completeness=0.3, model_domain="Bacteria"
    )
    utr = builders.sequence(
        accessions=[builders.accession("ENSEMBL_CODING", "SO:0000205")], rfam_hits=[hit]
    )
    status = qa.status(builders.context(), utr, "ncRNA")
    assert status.possible_contamination.has_issue


def test_ncrnas_from_a_coding_database_are_still_qa_checked():
    from .. import builders

    hit = builders.rfam_hit(
        "RF00177", "SO:0000650", sequence_completeness=0.3, model_domain="Bacteria"
    )
    srna = builders.sequence(
        accessions=[builders.accession("REGULONDB", "SO:0000655")], rfam_hits=[hit]
    )
    status = qa.status(builders.context(), srna, "ncRNA")
    assert status.possible_contamination.has_issue


def test_utrs_from_a_coding_database_get_no_orf_flags():
    # Release-29: ORF checks alone put QA warnings on 64k coding-database UTRs.
    from .. import builders

    utr = builders.sequence(
        accessions=[builders.accession("ENSEMBL_CODING", "SO:0000205")],
        possible_orf=True,
        possible_orf_stopfree=True,
        possible_orf_tcode=True,
    )
    status = qa.status(builders.context(), utr, "ncRNA")
    assert status.possible_orf.has_issue is None
    assert status.possible_orf_stopfree.has_issue is None
    assert status.possible_orf_tcode.has_issue is None
    assert not status.has_issue
