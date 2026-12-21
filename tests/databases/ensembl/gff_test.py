# -*- coding: utf-8 -*-

from rnacentral_pipeline.databases.ensembl import gff

GENE_ONLY = (
    "##gff-version 3\n"
    "##sequence-region Chromosome 1 1000\n"
    "# genome-build EBI ASM996v1\n"
    "Chromosome\tena\tncRNA_gene\t86216\t86293\t.\t-\t.\t"
    "ID=gene:EBG00000000222;Name=tRNA-Val;biotype=tRNA;gene_id=EBG00000000222\n"
)


def load(tmp_path, text):
    path = tmp_path / "genes.gff3"
    path.write_text(text)
    return gff.load_coordinates(path, assembly_id="ASM996v1")


# Thermococcus kodakarensis lists its ncRNAs as genes alone, with no transcript or exon.
def test_an_ncrna_gene_without_transcripts_is_its_own_transcript(tmp_path):
    info = load(tmp_path, GENE_ONLY)["EBG00000000222"]
    assert info.so_rna_type == "SO:0000253"
    (region,) = info.regions
    assert (region.chromosome, region.strand.value) == ("Chromosome", -1)
    assert [(e.start, e.stop) for e in region.exons] == [(86216, 86293)]


def test_an_unknown_biotype_falls_back_to_a_generic_ncrna(tmp_path):
    text = GENE_ONLY.replace("biotype=tRNA", "biotype=mystery")
    assert load(tmp_path, text)["EBG00000000222"].so_rna_type == "SO:0000655"


# Maize B73 v5 lists its ncRNAs as plain genes with a misc_non_coding biotype.
MISC_NON_CODING = (
    "##gff-version 3\n"
    "1\tensembl\tgene\t106148\t106620\t.\t-\t.\t"
    "ID=gene:Zm00001eb000030;biotype=misc_non_coding;gene_id=Zm00001eb000030\n"
    "1\tensembl\ttranscript\t106148\t106620\t.\t-\t.\t"
    "ID=transcript:Zm00001eb000030_T001;Parent=gene:Zm00001eb000030;"
    "biotype=misc_non_coding;transcript_id=Zm00001eb000030_T001\n"
    "1\tensembl\texon\t106148\t106404\t.\t-\t.\tParent=transcript:Zm00001eb000030_T001\n"
    "1\tensembl\texon\t106486\t106620\t.\t-\t.\tParent=transcript:Zm00001eb000030_T001\n"
    "1\tensembl\tgene\t1\t900\t.\t+\t.\t"
    "ID=gene:Zm00001eb000010;biotype=protein_coding;gene_id=Zm00001eb000010\n"
    "1\tensembl\tmRNA\t1\t900\t.\t+\t.\t"
    "ID=transcript:Zm00001eb000010_T001;Parent=gene:Zm00001eb000010;"
    "biotype=protein_coding\n"
)


def test_misc_non_coding_genes_are_indexed(tmp_path):
    mapping = load(tmp_path, MISC_NON_CODING)
    info = mapping["Zm00001eb000030_T001"]
    assert info.so_rna_type == "SO:0000655"
    (region,) = info.regions
    assert [(e.start, e.stop) for e in region.exons] == [
        (106148, 106404),
        (106486, 106620),
    ]
    assert "Zm00001eb000010_T001" not in mapping
