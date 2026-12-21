# -*- coding: utf-8 -*-

"""
Copyright [2009-2017] EMBL-European Bioinformatics Institute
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

import pytest
from Bio.SeqFeature import SeqFeature

from rnacentral_pipeline.databases.ensembl.vertebrates import helpers

from .helpers import feature_for, features, first_feature_for


@pytest.fixture(scope="module")  # pylint: disable=no-member
def human_12():
    return features("test-data/ensembl/Homo_sapiens.GRCh38.chromosome.12.dat")


def test_it_gets_transcript_id(human_12):
    assert (
        helpers.transcript(feature_for(human_12, "ENST00000546223.1"))
        == "ENST00000546223.1"
    )


@pytest.mark.parametrize(
    "transcript_id,notes",
    [
        ("ENST00000540226.2", ["lncRNA"]),
    ],
)
def test_it_can_get_notes(human_12, transcript_id, notes):
    assert helpers.notes(feature_for(human_12, transcript_id)) == notes


@pytest.mark.parametrize(
    "transcript_id,note_data",
    [
        ("ENST00000432994.2", {"transcript_id": ["ENST00000432994.2"]}),
    ],
)
def test_it_can_get_grouped_notes(human_12, transcript_id, note_data):
    feature = feature_for(human_12, transcript_id)
    assert helpers.note_data(feature) == note_data


@pytest.mark.parametrize(
    "transcript_id,status",
    [
        ("ENST00000534526.7", False),  # mRNA, protein-coding
        ("ENST00000550091.5", True),  # misc_RNA, protein_coding_CDS_not_defined
        ("ENST00000494275.5", False),  # misc_RNA, retained_intron
        ("ENST00000531134.8", False),  # mRNA, protein-coding
        ("ENST00000611210.1", True),  # misc_RNA, misc_RNA
        ("ENST00000516089.1", True),  # misc_RNA, scaRNA
        ("ENST00000472289.5", False),  # mRNA, protein-coding
        ("ENST00000497153.5", True),  # misc_RNA, protein_coding_CDS_not_defined
    ],
)
def test_can_detect_if_is_noncoding(human_12, transcript_id, status):
    feature = first_feature_for(human_12, transcript_id)
    assert helpers.is_ncrna(feature) == status


# RefSeq names Apis's mitochondrial tRNAs by location; reading "1:6734..6802" as a version crashed the parse.
@pytest.mark.parametrize(
    "standard_name,version",
    [
        ("ENST00000516089.1", "1"),
        ("AT1G01448.2", "2"),
        ("NC_001566.1:6734..6802", "1"),
        ("PF3D7_1425100", "1"),
    ],
)
def test_seq_version_is_a_trailing_number_or_one(standard_name, version):
    from Bio.SeqFeature import SeqFeature

    feature = SeqFeature(type="misc_RNA", qualifiers={"standard_name": [standard_name]})
    assert helpers.seq_version(feature) == version


# Mus spretus SPRET_EiJ_v3 (ensembl 2023_06): no /locus_tag, symbol only in the note
SPRETUS_GENE = SeqFeature(
    type="gene",
    qualifiers={
        "gene": ["ENSMSPG00010000507.1"],
        "note": [
            "predicted gene, 26214 [Source:MGI Symbol;Acc:MGI:5455991];"
            "parent_gene_display_xref=Gm26214"
        ],
    },
)


def test_projected_genes_take_their_symbol_from_the_note():
    assert helpers.gene_symbol(SPRETUS_GENE) == "Gm26214"


def test_projected_gene_descriptions_drop_the_source_and_display_xref():
    assert (
        helpers.description(
            None, SPRETUS_GENE, None, "Mus spretus", "western wild mouse"
        )
        == "Mus spretus (western wild mouse) predicted gene, 26214"
    )


def test_the_locus_tag_is_the_symbol_when_present():
    gene = SeqFeature(type="gene", qualifiers={"locus_tag": ["Gm6679"]})
    assert helpers.gene_symbol(gene) == "Gm6679"


def test_projected_gene_descriptions_drop_the_projection_note():
    # Brassica oleracea (community_canseq 2014): text follows the [Source:...] tag
    gene = SeqFeature(
        type="gene",
        qualifiers={
            "note": [
                "HVA22 homologue E [Source:TAIR;Acc:AT5G50720]"
                "(projected from arabidopsis_thaliana,AT5G50720)"
            ]
        },
    )
    assert (
        helpers.description(None, gene, None, "Brassica oleracea var. oleracea")
        == "Brassica oleracea var. oleracea HVA22 homologue E"
    )
