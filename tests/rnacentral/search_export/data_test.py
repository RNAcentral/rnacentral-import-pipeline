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

import json

import pytest
from lxml import etree as ET

from rnacentral_pipeline.rnacentral.search_export import data


def test_create_tag_with_complete_dict():
    root = ET.Element("a")
    entry = {"attrib": {"name": "bob"}, "text": "nice"}
    element = data.create_tag(root, "example", entry)
    assert element.tag == "example"
    assert element.attrib == {"name": "bob"}
    assert element.text == "nice"
    assert element in list(root)


def create_tag_can_handle_unicode():
    root = ET.Element("a")
    entry = "tRNA Asp ⊄UC"
    element = data.create_tag(root, "example", entry)
    assert element.tag == "example"
    assert element.attrib == {}
    assert element.text == "tRNA Asp ⊄UC"
    assert element in list(root)


def test_create_tag_can_use_simple_text():
    root = ET.Element("a")
    element = data.create_tag(root, "example", "hi")
    assert element.tag == "example"
    assert element.attrib == {}
    assert element.text == "hi"
    assert element in list(root)


def test_create_tag_can_use_simple_text_and_attribs():
    root = ET.Element("a")
    attrib = {"type": "important"}
    element = data.create_tag(root, "example", "hi", attrib=attrib)
    assert element.tag == "example"
    assert element.attrib == {"type": "important"}
    assert element.text == "hi"
    assert element in list(root)


def test_create_tag_overrides_given_attributes_with_tag_dict():
    root = ET.Element("a")
    entry = {"attrib": {"name": "bob"}, "text": "nice"}
    attrib = {"name": "steve", "help": "never"}
    element = data.create_tag(root, "example", entry, attrib=attrib)
    assert element.attrib == {"name": "bob", "help": "never"}
    assert element.text == "nice"
    assert element in list(root)


def test_parse_note_can_parse_space_note():
    assert data.parse_note("GO:3333 SO:5000 extra") == {
        "GO": {"GO:3333"},
        "SO": {"SO:5000"},
    }


def test_parse_note_can_handle_json_note():
    ans = {"ontology": {"GO": ["GO:100"]}}
    assert data.parse_note(json.dumps(ans)) == ans


def test_can_build_references_with_complex_note():
    refs = data.note_references(
        [
            "6911",
            "6911",
            "Quality score:93.74 Alignment:reference ECO:0000053 SO:0001000 GO:0003735 GO:0005840",
        ]
    )
    assert sorted(refs, key=lambda d: d["attrib"]["dbkey"]) == [
        {"attrib": {"dbname": "ECO", "dbkey": "ECO:0000053"}},
        {"attrib": {"dbname": "GO", "dbkey": "GO:0003735"}},
        {"attrib": {"dbname": "GO", "dbkey": "GO:0005840"}},
        {"attrib": {"dbname": "SO", "dbkey": "SO:0001000"}},
    ]


def test_references_build_correct_data():
    xrefs = []
    notes = [
        "",  # Old style empty note
        "GO:3333 SO:5000 extra",  # Old style note
        None,  # New style empty note
        json.dumps({"ontology": {"GO": ["GO:100"]}}),
        json.dumps({"GO": ["GO:500", "GO:100"]}),
    ]
    val = data.references(
        10,
        xrefs,
        [10000, None, 50000],
        [None, "10.1093/nar/9.13.2999", "", "10.1016/s0923-1811(03)00030-6"],
        notes,
    )
    assert val == [
        {"attrib": {"dbname": "PUBMED", "dbkey": "10000"}},
        {"attrib": {"dbname": "PUBMED", "dbkey": "50000"}},
        {"attrib": {"dbname": "DOI", "dbkey": "10.1093/nar/9.13.2999"}},
        {"attrib": {"dbname": "DOI", "dbkey": "10.1016/s0923-1811(03)00030-6"}},
        {"attrib": {"dbname": "GO", "dbkey": "GO:3333"}},
        {"attrib": {"dbname": "SO", "dbkey": "SO:5000"}},
        {"attrib": {"dbname": "GO", "dbkey": "GO:100"}},
        {"attrib": {"dbname": "GO", "dbkey": "GO:500"}},
        {"attrib": {"dbname": "ncbi_taxonomy_id", "dbkey": "10"}},
    ]


def notes_can_parse_weird_notes():
    notes = [
        "Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence NAS] [PMID 9159473]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence TAS] [PMID 9443958]; GO_process: GO:0006414 - translational elongation [Evidence NAS] [PMID 9159473]",
        '{"text": ["Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence IC] [PMID 9023104]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence ISM] [PMID 9023104]; GO_process: GO:0006414 - translational elongation [Evidence IC] [PMID 9023104]"]}',
        '{"isotype": "Val", "anticodon_positions": [{"relative_stop": 37, "relative_start": 35}], "anticodon": "AAC", "url": "http://gtrnadb.ucsc.edu/genomes/eukaryota/Scere3/genes/tRNA-Val-AAC-2-1.html", "score": 66.3}',
        "Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence NAS] [PMID 9159473]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence TAS] [PMID 9443958]; GO_process: GO:0006414 - translational elongation [Evidence NAS] [PMID 9159473]",
        '{"text": ["Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence IC] [PMID 9023104]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence ISM] [PMID 9023104]; GO_process: GO:0006414 - translational elongation [Evidence IC] [PMID 9023104]"]}',
        '{"text": ["Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence IC] [PMID 9023104]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence ISM] [PMID 9023104]; GO_process: GO:0006414 - translational elongation [Evidence IC] [PMID 9023104]"]}',
        '{"text": ["Covariance Model: Eukaryote; CM Score: 67.95", "Legacy ID: chrXV.trna15-ValAAC"], "ontology": ["ECO:0000202", "GO:0030533", "SO:0000253"]}',
        "Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence NAS] [PMID 9159473]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence TAS] [PMID 9443958]; GO_process: GO:0006414 - translational elongation [Evidence NAS] [PMID 9159473]",
        '{"text": ["Covariance Model: Eukaryote; CM Score: 67.95", "Legacy ID: chrXV.trna15-ValAAC"], "ontology": ["ECO:0000202", "GO:0030533", "SO:0000253"]}',
        "Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence NAS] [PMID 9159473]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence TAS] [PMID 9443958]; GO_process: GO:0006414 - translational elongation [Evidence NAS] [PMID 9159473]",
        '{"text": ["Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence IC] [PMID 9023104]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence ISM] [PMID 9023104]; GO_process: GO:0006414 - translational elongation [Evidence IC] [PMID 9023104]"]}',
        "Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence NAS] [PMID 9159473]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence TAS] [PMID 9443958]; GO_process: GO:0006414 - translational elongation [Evidence NAS] [PMID 9159473]",
        '{"text": ["Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence IC] [PMID 9023104]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence ISM] [PMID 9023104]; GO_process: GO:0006414 - translational elongation [Evidence IC] [PMID 9023104]"]}',
        '{"text": ["Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence IC] [PMID 9023104]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence ISM] [PMID 9023104]; GO_process: GO:0006414 - translational elongation [Evidence IC] [PMID 9023104]"]}',
        '{"text": ["Valine tRNA (tRNA-Val), predicted by tRNAscan-SE analysis; GO_component: GO:0005829 - cytosol [Evidence IC] [PMID 9023104]; GO_function: GO:0030533 - triplet codon-amino acid adaptor activity [Evidence ISM] [PMID 9023104]; GO_process: GO:0006414 - translational elongation [Evidence IC] [PMID 9023104]"]}',
    ]
    refs = data.note_references(notes)
    assert refs


MRNA_TREE = [("SO:0000673", "transcript"), ("SO:0000234", "mRNA")]
UTR_TREE = [("SO:0000836", "mRNA_region"), ("SO:0000204", "five_prime_UTR")]
NCRNA_TREE = [("SO:0000655", "ncRNA")]


# RNAcentral is an ncRNA database: entries only in coding databases rank below every ncRNA.
# Precompute has stored both display names and descr, so either must demote.
@pytest.mark.parametrize("rna_type,tree", [("mRNA", MRNA_TREE), ("ncRNA", UTR_TREE)])
@pytest.mark.parametrize(
    "dbs",
    [
        ["Ensembl coding"],
        ["ENSEMBL_CODING"],
        ["SGD coding"],
        ["SGD_CODING"],
        ["ENA coding"],
        ["ENA_CODING"],
        ["RegulonDB"],
        ["REGULONDB"],
        ["Ensembl coding", "SGD coding"],
    ],
)
def test_coding_only_entries_rank_below_any_active_ncrna(rna_type, tree, dbs):
    clean = {"has_issue": False}
    flagged = {"has_issue": True}
    human_mrna = data.boost(9606, ["N"], [rna_type], tree, dbs, clean)
    worst_ncrna = data.boost(1, ["N"], ["misc_RNA"], NCRNA_TREE, ["ENA"], flagged)
    assert float(human_mrna) < float(worst_ncrna)


# ZWD and Ensembl already provide UTR elements; those, and shared sequences, keep their rank.
@pytest.mark.parametrize(
    "dbs",
    [
        ["ZWD"],
        ["Ensembl coding", "ZWD"],
        ["SGD_CODING", "SGD"],
        ["ENA_CODING", "ENA"],
    ],
)
def test_utr_elements_from_other_databases_keep_their_rank(dbs):
    clean = {"has_issue": False}
    assert data.boost(9606, ["N"], ["ncRNA"], UTR_TREE, dbs, clean) == "3"


def test_ncrnas_from_a_coding_database_keep_their_rank():
    clean = {"has_issue": False}
    srna = data.boost(511145, ["N"], ["ncRNA"], NCRNA_TREE, ["RegulonDB"], clean)
    assert srna == data.boost(511145, ["N"], ["ncRNA"], NCRNA_TREE, ["ENA"], clean)


def test_ncrna_boost_is_unchanged():
    clean = {"has_issue": False}
    tree = NCRNA_TREE + [("SO:0001877", "lncRNA")]
    assert data.boost(9606, ["N"], ["lncRNA"], tree, ["Ensembl"], clean) == "3"


def closed_over(func, var):
    cells = (c.cell_contents for c in func.__closure__)
    return dict(zip(func.__code__.co_freevars, cells))[var]


def exported_field_names(spec):
    names = set()
    for func in spec:
        if func.__name__.startswith("section_"):
            names |= exported_field_names(closed_over(func, "spec"))
        elif "_field-" in func.__name__:
            names.add(func.__name__.split("_field-", 1)[1])
    return names


# Agreed in the Nov 2026 search field review: nothing searches or displays these.
@pytest.mark.parametrize(
    "name",
    [
        "active",
        "journal",
        "insdc_submission",
        "rfam_clan",
        "pdbid_entityid",
        "secondary_structure_source",
        "function",
        "overlaps_with",
        "no_overlaps_with",
    ],
)
def test_unused_fields_are_not_exported(name):
    names = exported_field_names(closed_over(data.builder, "spec"))
    assert "boost" in names
    assert name not in names


def exported_field(name, spec=None):
    if spec is None:
        spec = closed_over(data.builder, "spec")
    for func in spec:
        if func.__name__.startswith("section_"):
            found = exported_field(name, closed_over(func, "spec"))
            if found:
                return found
        elif func.__name__.endswith("_field-" + name):
            return func


# ENA gives one locus_tag and product per cross-reference, so the same value repeats.
@pytest.mark.parametrize(
    "name,key", [("locus_tag", "locus_tags"), ("product", "products")]
)
def test_repeated_values_are_written_once(name, key):
    root = ET.Element("additional_fields")
    exported_field(name)(root, {key: ["b", "a", "b", None]})
    assert sorted(f.text for f in root) == ["a", "b"]
