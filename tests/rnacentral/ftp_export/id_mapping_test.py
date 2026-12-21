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

from tests.helpers import run_with_buffer

QUERY = "files/ftp-export/id-mapping/id_mapping.sql"


def rows_for(rna_id):
    """
    The id_mapping.tsv rows the export query writes for one URS_taxid, each
    split into its six columns.
    """
    upi, taxid = rna_id.split("_")
    out = run_with_buffer(
        QUERY,
        # The full export disables nested loops to force hash joins; for one
        # URS that would hash the whole tables, so let it use the indexes.
        ("SET enable_nestloop = off;\n", ""),
        (
            "where\n",
            f"where\n    xref.urs = '{upi}' and xref.taxid = {int(taxid)}\n    and",
        ),
        # Production runs one query per URS-last-character chunk.
        (":'chunk'", upi[-1]),
    )
    lines = out.getvalue().splitlines()
    assert lines, f"Found nothing for {rna_id}"
    return [line.split("\t") for line in lines]


@pytest.mark.parametrize(
    "rna_id,expected",
    [
        (
            "URS000018F875_9606",
            [
                [
                    "URS000018F875",
                    "ENSEMBL",
                    "ENST00000523510",
                    "9606",
                    "lncRNA",
                    "ENSG00000254166.5",
                ],
                [
                    "URS000018F875",
                    "ENSEMBL_GENCODE",
                    "ENST00000523510",
                    "9606",
                    "lncRNA",
                    "ENSG00000254166.5",
                ],
                [
                    "URS000018F875",
                    "EXPRESSION_ATLAS",
                    "EXPRESSIONATLAS:ENSG00000254166",
                    "9606",
                    "lncRNA",
                    "ENSG00000254166",
                ],
                [
                    "URS000018F875",
                    "GENECARDS",
                    "GENECARDS:CASC19:URS000018F875_9606",
                    "9606",
                    "lncRNA",
                    "CASC19",
                ],
                [
                    "URS000018F875",
                    "GENECARDS",
                    "GENECARDS:PCAT2:URS000018F875_9606",
                    "9606",
                    "lncRNA",
                    "PCAT2",
                ],
                ["URS000018F875", "HGNC", "HGNC:45089", "9606", "lncRNA", "PCAT2"],
                [
                    "URS000018F875",
                    "LNCBOOK",
                    "HSALNT0349802",
                    "9606",
                    "lncRNA",
                    "HSALNG0068422",
                ],
                [
                    "URS000018F875",
                    "LNCIPEDIA",
                    "lnc-FAM84B-15:133",
                    "9606",
                    "lncRNA",
                    "lnc-FAM84B-15",
                ],
                [
                    "URS000018F875",
                    "MALACARDS",
                    "MALACARDS:CASC19:URS000018F875_9606",
                    "9606",
                    "lncRNA",
                    "CASC19",
                ],
                [
                    "URS000018F875",
                    "MALACARDS",
                    "MALACARDS:PCAT2:URS000018F875_9606",
                    "9606",
                    "lncRNA",
                    "PCAT2",
                ],
                ["URS000018F875", "NONCODE", "NONHSAT129016", "9606", "lncRNA", ""],
                ["URS000018F875", "REFSEQ", "NR_119373", "9606", "lncRNA", "PCAT2"],
            ],
        ),
        (
            "URS0000672F0E_7955",
            [
                [
                    "URS0000672F0E",
                    "ENSEMBL",
                    "ENSDART00000171022",
                    "7955",
                    "Y_RNA",
                    "ENSDARG00000100903.1",
                ],
                [
                    "URS0000672F0E",
                    "EXPRESSION_ATLAS",
                    "EXPRESSIONATLAS:ENSDARG00000100903",
                    "7955",
                    "Y_RNA",
                    "ENSDARG00000100903",
                ],
                ["URS0000672F0E", "RFAM", "RF00019", "7955", "Y_RNA", ""],
            ],
        ),
        (
            "URS0000000096_9606",
            [
                [
                    "URS0000000096",
                    "ENA",
                    "DQ583192.1:1..30:ncRNA",
                    "9606",
                    "piRNA",
                    "piR-50304",
                ],
                [
                    "URS0000000096",
                    "GENECARDS",
                    "GENECARDS:piR-33011:URS0000000096_9606",
                    "9606",
                    "piRNA",
                    "piR-33011",
                ],
                [
                    "URS0000000096",
                    "PIRBASE",
                    "piR-hsa-13501",
                    "9606",
                    "piRNA",
                    "",
                ],
            ],
        ),
        # URS0002315F8A_1798 (an RFAM-sourced pre_miRNA example) was here,
        # but its accession has since been retired (xref.deleted='Y' on
        # both rows) - URS0000D9E17A_63 below already exercises the
        # RFAM-only-source path, so it wasn't replaced.
        (
            # A repeat element - the same Rfam family match legitimately
            # shows up 127 times, once per copy scattered across the genome.
            "URS0000D9E17A_63",
            [
                [
                    "URS0000D9E17A",
                    "RFAM",
                    "RF01317",
                    "63",
                    "other",
                    "",
                ]
            ]
            * 127,
        ),
        # (
        #     "URS000069C337_9606",
        #     [
        #         ["URS000069C337_9606", "ENSEMBL", "ENST00000401212", 9606, "pre-miRNA", "MIR298"],
        #         ["URS000069C337_9606", "GENECARDS", "", 9606, "pre-miRNA", "MIR298"],
        #         ["URS000069C337_9606", "MALACARDS", "", 9606, "pre-miRNA", "MIR298"],
        #         ["URS000069C337_9606", "MIRBASE", "", 9606, "pre-miRNA", "MIR298"],
        #         ["URS000069C337_9606", "REFSEQ", "", 9606, "pre-miRNA", "MIR298"],
        #     ]
        # ),
    ],
)
@pytest.mark.db
def test_can_create_expected_exports(rna_id, expected):
    assert sorted(rows_for(rna_id)) == expected


# One row per per-database rule in the query, as the old Python IdMapping
# wrote them (checked identical on 110,929 rows when the query took it over).
@pytest.mark.db
@pytest.mark.parametrize(
    "rna_id,row",
    [
        # PDBE: renamed PDB, accession <pdb id>_<chain>
        (
            "URS000053F313_559292",
            ["URS000053F313", "PDB", "3JCM_F", "559292", "snRNA", ""],
        ),
        # ENA piRNA: the gene is the product
        (
            "URS0000001E21_10090",
            [
                "URS0000001E21",
                "ENA",
                "DQ546677.1:1..28:ncRNA",
                "10090",
                "piRNA",
                "piR-14789",
            ],
        ),
        # Rfam pre_miRNA: the gene is <acc>/<start>-<stop>
        (
            "URS0000007340_9669",
            [
                "URS0000007340",
                "RFAM",
                "RF00676",
                "9669",
                "pre_miRNA",
                "NW_025421290.1/49137682-49137778",
            ],
        ),
        # TAIR: accession and gene swap
        (
            "URS0000A76AE2_3702",
            ["URS0000A76AE2", "TAIR", "AT5G05705", "3702", "lncRNA", "AT5G05705.1"],
        ),
        # ENSEMBL_CODING: an mRNA and its UTRs share one ENST id, so each row
        # carries its own accession
        (
            "URS000520B717_8364",
            [
                "URS000520B717",
                "ENSEMBL_CODING",
                "ENSXETT00000001690.4:three_prime_UTR",
                "8364",
                "ncRNA",
                "ENSXETG00000004683.5",
            ],
        ),
    ],
)
def test_each_database_rule(rna_id, row):
    assert row in rows_for(rna_id)
