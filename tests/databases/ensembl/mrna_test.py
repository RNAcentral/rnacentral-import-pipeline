# -*- coding: utf-8 -*-

"""
Copyright [2009-2026] EMBL-European Bioinformatics Institute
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

from pathlib import Path
from types import SimpleNamespace

import pytest

from rnacentral_pipeline.databases.data.regions import Strand
from rnacentral_pipeline.databases.ensembl import mrna

GFF = Path("test-data/ensembl/Homo_sapiens.GRCh38.mrna.gff3")


@pytest.fixture(scope="module")
def entries():
    with open("test-data/ensembl/Homo_sapiens.GRCh38.mrna.embl", "r") as raw:
        return {e.accession: e for e in mrna.parse(raw, GFF)}


def exons(entry):
    return [(e.start, e.stop) for e in entry.regions[0].exons]


def related(entry):
    return [(r.sequence_id, r.relationship) for r in entry.related_sequences]


def test_builds_one_entry_per_mrna_and_utr(entries):
    types = [e.rna_type for e in entries.values()]
    assert types.count("SO:0000234") == 17
    assert types.count("SO:0000204") == 4
    assert types.count("SO:0000205") == 4
    assert all(e.database == "ENSEMBL_CODING" for e in entries.values())
    assert all(e.is_valid() for e in entries.values())


def test_builds_the_mrna(entries):
    entry = entries["ENST00000615165.1"]
    assert entry.primary_id == "ENST00000615165"
    assert entry.seq_version == "1"
    assert entry.ncbi_tax_id == 9606
    assert entry.feature_name == "mRNA"
    assert entry.description == "Homo sapiens (human) ENSG00000277196 mRNA"
    assert len(entry.sequence) == 1990
    assert entry.url == (
        "https://www.ensembl.org/feature-explorer/GCA_000001405.29/"
        "transcript:ENST00000615165"
    )


def test_spliced_utrs_on_the_minus_strand_match_ensembl(entries):
    five = entries["ENST00000615165.1:five_prime_UTR"]
    three = entries["ENST00000615165.1:three_prime_UTR"]
    assert five.regions[0].strand == Strand.reverse
    assert exons(five) == [(156447, 156497), (161689, 161750)]
    assert exons(three) == [(138082, 138479)]
    assert five.feature_name == "5'UTR"
    assert three.feature_name == "3'UTR"
    assert five.description == "Homo sapiens (human) ENSG00000277196 5' UTR"


def test_utrs_are_the_ends_of_the_mrna(entries):
    for accession in ["ENST00000615165.1", "ENST00000617983.1"]:
        mrna_seq = entries[accession].sequence
        assert mrna_seq.startswith(entries[f"{accession}:five_prime_UTR"].sequence)
        assert mrna_seq.endswith(entries[f"{accession}:three_prime_UTR"].sequence)


def test_links_the_mrna_and_utrs_both_ways(entries):
    assert related(entries["ENST00000617983.1"]) == [
        ("ENST00000617983.1:five_prime_UTR", "five_prime_utr"),
        ("ENST00000617983.1:three_prime_UTR", "three_prime_utr"),
    ]
    assert related(entries["ENST00000617983.1:five_prime_UTR"]) == [
        ("ENST00000617983.1", "mrna")
    ]
    assert related(entries["ENST00000617983.1:three_prime_UTR"]) == [
        ("ENST00000617983.1", "mrna")
    ]


def test_mitochondrial_mrnas_have_no_utrs(entries):
    entry = entries["ENST00000361390.2"]
    assert entry.description == "Homo sapiens (human) MT-ND1 mRNA"
    assert related(entry) == []
    assert "ENST00000361390.2:five_prime_UTR" not in entries


def test_only_protein_coding_transcripts_are_kept_with_their_tags(tmp_path):
    gff = tmp_path / "genes.gff3"
    gff.write_text(
        "1\thavana\tmRNA\t1\t9\t.\t+\t.\tID=transcript:ENST1;Parent=gene:ENSG1;"
        "biotype=protein_coding;tag=gencode_basic,MANE_Select,Ensembl_canonical\n"
        "1\thavana\tmRNA\t1\t9\t.\t+\t.\tID=transcript:ENST2;Parent=gene:ENSG1;"
        "biotype=nonsense_mediated_decay\n"
        "1\thavana\tlnc_RNA\t1\t9\t.\t+\t.\tID=transcript:ENST3;Parent=gene:ENSG2;"
        "biotype=protein_coding\n"
    )
    assert mrna.protein_coding(gff) == {
        "ENST1": ("ENSG1", ["Ensembl_canonical", "MANE_Select"], "ENST1")
    }


def test_genes_stand_in_only_when_the_gff3_has_no_transcripts(tmp_path):
    gff = tmp_path / "genes.gff3"
    gff.write_text(
        "1\tena\tgene\t1\t9\t.\t+\t.\tID=gene:G1;biotype=protein_coding\n"
        "1\tena\tgene\t1\t9\t.\t+\t.\tID=gene:G2;biotype=nontranslating_CDS\n"
    )
    assert mrna.protein_coding(gff) == {"G1": ("G1", [], None)}
    with gff.open("a") as raw:
        raw.write(
            "1\tena\tmRNA\t1\t9\t.\t+\t.\tID=transcript:T1;Parent=gene:G1;"
            "biotype=nonsense_mediated_decay\n"
        )
    assert mrna.protein_coding(gff) == {}


def test_a_gff3_with_only_genes_still_yields_the_mrnas(entries, tmp_path):
    # Some genomes (e.g. Methanosarcina acetivorans) list genes but no
    # transcripts in the GFF3, while the EMBL still has the mRNAs.
    genes = {
        line.split("Parent=gene:")[1].split(";")[0]
        for line in GFF.read_text().splitlines()
        if "\tmRNA\t" in line
    }
    gff = tmp_path / "genes.gff3"
    gff.write_text(
        "#!genome-build-accession GCA_000001405.29\n"
        + "".join(
            f"1\tena\tgene\t1\t9\t.\t+\t.\tID=gene:{g};biotype=protein_coding\n"
            for g in sorted(genes)
        )
    )
    with open("test-data/ensembl/Homo_sapiens.GRCh38.mrna.embl", "r") as raw:
        found = {e.accession for e in mrna.parse(raw, gff)}
    assert found == set(entries)


def test_the_mrna_keeps_its_protein_xrefs_and_tags(entries):
    entry = entries["ENST00000361390.2"]
    assert entry.xref_data == {
        "Uniprot/SWISSPROT": ["P03886"],
        "RefSeq_peptide": ["YP_003024026"],
        "Uniprot/SPTREMBL": ["U5Z754"],
        "HGNC": ["HGNC:7455"],
    }
    assert entry.note_data["tags"] == ["Ensembl_canonical"]
    assert "tags" not in entries["ENST00000615165.1"].note_data


def test_the_mrna_records_its_cds_span(entries):
    # Minus strand: the 5' UTR ends at 156447, the 3' UTR starts at 138479
    assert entries["ENST00000615165.1"].note_data["cds"] == [138480, 156446]
    assert entries["ENST00000617983.1"].note_data["cds"] == [72838, 74124]


def test_utrs_carry_no_protein_xrefs(entries):
    utr = entries["ENST00000617983.1:five_prime_UTR"]
    assert utr.xref_data == {}
    assert utr.note_data == {}


def test_a_cds_starting_mid_codon_records_its_phase(tmp_path):
    # Ensembl marks an incomplete start with /codon_start; its first CDS base
    # is then the second or third base of a codon.
    text = open("test-data/ensembl/Homo_sapiens.GRCh38.mrna.embl").read()
    cds = 'FT                   /protein_id="ENSP00000482514'
    assert text.count(cds) == 1
    embl = tmp_path / "genes.embl"
    embl.write_text(text.replace(cds, 'FT                   /codon_start="2"\n' + cds))
    with open(embl) as raw:
        found = {e.accession: e for e in mrna.parse(raw, GFF)}
    shifted = [e for e in found.values() if e.note_data.get("cds_phase")]
    assert [e.note_data["cds_phase"] for e in shifted] == [1]
    assert all(
        "cds_phase" not in e.note_data for e in found.values() if e not in shifted
    )


def test_keeps_isoforms_whose_ids_contain_a_dot():
    gff = Path("test-data/ensembl/Plasmodium_falciparum_3D7.mrna.gff3")
    with open("test-data/ensembl/Plasmodium_falciparum_3D7.mrna.embl", "r") as raw:
        found = list(mrna.parse(raw, gff))
    mrnas = {e.accession: e for e in found if e.rna_type == "SO:0000234"}
    assert set(mrnas) == {
        "GCA_000002765.3:PF3D7_0206900.1",
        "GCA_000002765.3:PF3D7_0206900.2",
        "GCA_000002765.3:PF3D7_1002400.1",
        "GCA_000002765.3:PF3D7_1002400.2",
    }
    for entry in mrnas.values():
        links = {r.relationship for r in entry.related_sequences}
        assert links == {"five_prime_utr", "three_prime_utr"}


def test_ids_with_several_dots_get_a_default_version(tmp_path):
    # Fission yeast and worm transcripts look like SPAC1002.05c.1
    files = {}
    for ext in ("embl", "gff3"):
        text = open(f"test-data/ensembl/Plasmodium_falciparum_3D7.mrna.{ext}").read()
        files[ext] = tmp_path / f"genes.{ext}"
        files[ext].write_text(text.replace("PF3D7_0206900.1", "PF3D7_0206900.05c.1"))
    with open(files["embl"]) as raw:
        found = {e.accession: e for e in mrna.parse(raw, files["gff3"])}
    assert found["GCA_000002765.3:PF3D7_0206900.05c.1"].seq_version == "1"
    assert found["GCA_000002765.3:PF3D7_0206900.2"].seq_version == "2"


def test_ids_whose_dot_is_not_a_version_are_kept_whole():
    gff = Path("test-data/ensembl/Plasmodium_falciparum_3D7.mrna.gff3")
    with open("test-data/ensembl/Plasmodium_falciparum_3D7.mrna.embl", "r") as raw:
        found = {e.accession: e for e in mrna.parse(raw, gff)}
    for suffix in ("", ":five_prime_UTR"):
        entry = found[f"GCA_000002765.3:PF3D7_0206900.2{suffix}"]
        assert entry.primary_id == "PF3D7_0206900.2"
        assert entry.url.endswith("transcript:PF3D7_0206900.2")


def test_regions_use_the_assembly_id_rnacentral_chose():
    # The EMBL header says GCA_000002765, which no ensembl_assembly row has, so the load dropped them
    gff = Path("test-data/ensembl/Plasmodium_falciparum_3D7.mrna.gff3")
    with open("test-data/ensembl/Plasmodium_falciparum_3D7.mrna.embl", "r") as raw:
        found = list(mrna.parse(raw, gff, assembly_id="GCA000002765v3"))
    assert found
    assert {r.assembly_id for e in found for r in e.regions} == {"GCA000002765v3"}


def test_a_merged_taxid_becomes_the_one_ncbi_replaced_it_with():
    # Release 29: oyster and Muscovy duck EMBL files carry taxids NCBI has merged
    taxonomy = {"9606": SimpleNamespace(replaced_by=63221)}
    with open("test-data/ensembl/Homo_sapiens.GRCh38.mrna.embl", "r") as raw:
        found = {e.ncbi_tax_id for e in mrna.parse(raw, GFF, taxonomy=taxonomy)}
    assert found == {63221}
