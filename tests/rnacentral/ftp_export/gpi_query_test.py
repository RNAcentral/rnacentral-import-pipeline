# -*- coding: utf-8 -*-

"""
Copyright [2009-2024] EMBL-European Bioinformatics Institute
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

from io import StringIO

from rnacentral_pipeline.rnacentral.ftp_export import gpi


def test_generic_query_selects_subset_flags_from_taxonomy():
    sql = str(gpi.generic_query())
    # LEFT, so an entry missing from rnc_taxonomy still reaches the full file.
    assert 'LEFT JOIN "rnc_taxonomy"' in sql
    assert '"rnc_taxonomy"."rank"=\'species\' is_species' in sql
    assert '"rnc_taxonomy"."reference_proteome" "in_reference_proteome"' in sql
    assert "WHERE" in sql and "'species'" not in sql.split("WHERE", 1)[1]


def entry_for(urs_taxid, **flags):
    return gpi.GpiEntry(
        urs_taxid=urs_taxid,
        description="d",
        rna_type="miRNA",
        symbol=None,
        precursors=set(),
        aliases=[],
        **flags,
    )


def test_write_routes_each_entry_to_its_subsets():
    entries = [
        entry_for("URS1_9606", is_species=True, in_reference_proteome=True),
        entry_for("URS2_10090", is_species=True),
        entry_for("URS3_1234", in_reference_proteome=True),
        entry_for("URS4_5678"),
    ]
    full, species, reference = StringIO(), StringIO(), StringIO()
    gpi.write(entries, full, species, reference)

    def ids(out):
        lines = out.getvalue().splitlines()
        assert lines[0] == "!gpi-version: 1.2"
        return [line.split("\t")[1] for line in lines[1:]]

    assert ids(full) == ["URS1_9606", "URS2_10090", "URS3_1234", "URS4_5678"]
    assert ids(species) == ["URS1_9606", "URS2_10090"]
    assert ids(reference) == ["URS1_9606", "URS3_1234"]
    # A subset line is the same line as in the full file.
    assert species.getvalue().splitlines()[1] == full.getvalue().splitlines()[1]


def test_write_gives_header_only_subsets_when_nothing_matches():
    full, species, reference = StringIO(), StringIO(), StringIO()
    gpi.write([entry_for("URS4_5678")], full, species, reference)
    assert species.getvalue() == reference.getvalue() == "!gpi-version: 1.2\n"


def test_gpi_write_output_format():
    entries = [
        gpi.GpiEntry(
            urs_taxid="URS00001_9606",
            description="test description",
            rna_type="miRNA",
            symbol="test-sym",
            precursors=set(),
            aliases=[],
        ),
    ]
    out = StringIO()
    gpi.write(entries, out)
    lines = out.getvalue().splitlines()
    assert lines[0] == "!gpi-version: 1.2"
    fields = lines[1].split("\t")
    assert len(fields) == 10
    assert fields[0] == "RNAcentral"
    assert fields[1] == "URS00001_9606"
    assert fields[2] == "test-sym"
    assert fields[3] == "test description"
    assert fields[5] == "miRNA"
    assert fields[6] == "taxon:9606"
