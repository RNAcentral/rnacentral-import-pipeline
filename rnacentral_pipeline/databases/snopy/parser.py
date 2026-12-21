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

import json
import typing as ty

from rnacentral_pipeline.databases.data import Entry

URL = "http://snoopy.med.miyazaki-u.ac.jp/snorna_db.cgi?mode=sno_info&id={}"

RNA_TYPES = {
    "C/D": "SO:0000593",
    "H/ACA": "SO:0000594",
}

SPECIES = {
    "Aegilops_tauschii": 37682,
    "Arabidopsis_thaliana": 3702,
    "Caenorhabditis_elegans": 6239,
    "Candida_albicans": 5476,
    "Canis_familiaris": 9615,
    "Cavia_porcellus": 10141,
    "Ciona_intestinalis": 7719,
    "Ciona_savignyi": 51511,
    "Danio_rerio": 7955,
    "Dasypus_novemcinctus": 9361,
    "Drosophila_melanogaster": 7227,
    "Echinops_telfairi": 9371,
    "Equus_caballus": 9796,
    "Erinaceus_europaeus": 9365,
    "Felis_catus": 9685,
    "Gallus_gallus": 9031,
    "Gasterosteus_aculeatus": 69293,
    "Gorilla_gorilla": 9593,
    "Homo_sapiens": 9606,
    "Hordeum_vulgare": 4513,
    "Loxodonta_africana": 9785,
    "Macaca_mulatta": 9544,
    "Microcebus_murinus": 30608,
    "Monodelphis_domestica": 13616,
    "Mus_musculus": 10090,
    "Myotis_lucifugus": 59463,
    "Ornithorhynchus_anatinus": 9258,
    "Oryctolagus_cuniculus": 9986,
    "Oryza_sativa": 4530,
    "Oryzias_latipes": 8090,
    "Otolemur_garnettii": 30611,
    "Pan_troglodytes": 9598,
    "Physcomitrium_patens": 3218,
    "Pongo_pygmaeus": 9600,
    "Rattus_norvegicus": 10116,
    "Saccharomyces_cerevisiae": 4932,
    "Schizosaccharomyces_pombe": 4896,
    "Sorex_araneus": 42254,
    "Spermophilus_tridecemlineatus": 43179,
    "Tetraodon_nigroviridis": 99883,
    "Triticum_aestivum": 4565,
    "Triticum_dicoccoides": 85692,
    "Tupaia_belangeri": 37347,
    "Tursiops_truncatus": 9739,
    "Varanus_komodoensis": 61221,
    "Xenopus_tropicalis": 8364,
}


def parse(handle: ty.IO) -> ty.Iterable[Entry]:
    for raw in json.load(handle):
        sno_id = raw["sno_id"]
        species = raw["organism"].replace("_", " ")
        notes = [
            f"{label}:{raw[key]}"
            for label, key in [
                ("Modification", "modification_type"),
                ("Target", "target_rna"),
                ("Organisation", "organization"),
            ]
            if raw[key]
        ]
        yield Entry(
            primary_id=sno_id,
            accession=f"SNOPY:{sno_id}",
            ncbi_tax_id=SPECIES[raw["organism"]],
            database="SNOPY",
            sequence=raw["sequence"].replace("U", "T"),
            regions=[],
            # Mixed or missing box types fall back to plain snoRNA
            rna_type=RNA_TYPES.get(raw["modification_type"], "SO:0000275"),
            url=URL.format(sno_id),
            seq_version="1",
            gene=raw["gene_name"],
            description=f"{species} small nucleolar RNA {raw['gene_name']}",
            note_data={"text": notes},
        )
