import io
import json

from rnacentral_pipeline.repeatmasker import taxa

# Excerpt of `famdb.py lineage -d root`: only taxa with families are listed
TREE = """\
1 root(0) [9]
├─1003335 Kluyveromyces marxianus DMKU3-1042(16)
│ * \tTaxon in Partition 16, Partition File Not Found
│ └─7742 Vertebrata <vertebrates>(0) [80]
│   │ │ └─9606 Homo sapiens(7) [12]
"""

TAXONOMY = [
    (131567, "cellular organisms"),
    (2759, "cellular organisms; Eukaryota"),
    (7742, "cellular organisms; Eukaryota; Vertebrata"),
    (9606, "cellular organisms; Eukaryota; Vertebrata; Homo sapiens"),
    (10090, "cellular organisms; Eukaryota; Vertebrata; Mus musculus"),
    (2, "cellular organisms; Bacteria"),
    (562, "cellular organisms; Bacteria; Escherichia coli"),
]


def test_dfam_taxa_reads_every_node():
    assert taxa.dfam_taxa(io.StringIO(TREE)) == {1, 1003335, 7742, 9606}


def test_map_taxa_uses_the_deepest_known_taxon():
    known = taxa.dfam_taxa(io.StringIO(TREE))
    assert dict(taxa.map_taxa(TAXONOMY, known)) == {
        131567: 1,
        2759: 1,
        7742: 7742,
        9606: 9606,
        10090: 7742,
        2: 1,
        562: 1,
    }


def test_split_groups_sequences_by_dfam_taxon(tmp_path):
    mapping = tmp_path / "taxa.tsv"
    mapping.write_text("9606\t9606\n10090\t7742\n562\t1\n")
    raw = tmp_path / "raw.json"
    entries = [
        ("URS0000000001_9606", "ACGT"),
        ("URS0000000002_10090", "GGCC"),
        ("URS0000000003_9606", "TTAA"),
        ("URS0000000004_562", "CCCC"),
        ("URS0000000005_4932", "AAAA"),
    ]
    raw.write_text(
        "".join(json.dumps({"id": i, "sequence": s}) + "\n" for i, s in entries)
    )

    taxa.split(raw, mapping, 1, tmp_path / "out")

    files = {f.name: f.read_text() for f in (tmp_path / "out").iterdir()}
    assert files == {
        "9606-0.fasta": ">URS0000000001_9606\nACGT\n",
        "9606-1.fasta": ">URS0000000003_9606\nTTAA\n",
        "7742-0.fasta": ">URS0000000002_10090\nGGCC\n",
        "1-0.fasta": ">URS0000000004_562\nCCCC\n",
        "1-1.fasta": ">URS0000000005_4932\nAAAA\n",
    }
