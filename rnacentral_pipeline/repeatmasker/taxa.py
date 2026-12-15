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

import csv
import json
import re
import typing as ty
from pathlib import Path

ROOT = 1

# A node line of `famdb.py lineage -d root`, such as "├─9606 Homo sapiens(7) [12]"
TREE_NODE = re.compile(r"^[^0-9]*?(\d+) .*\(\d+\)")


def dfam_taxa(handle: ty.TextIO) -> ty.Set[int]:
    """Taxids with Dfam families, from the tree `famdb.py lineage -d root` prints."""
    found = set()
    for line in handle:
        match = TREE_NODE.match(line)
        if match:
            found.add(int(match.group(1)))
    return found


def map_taxa(
    taxonomy: ty.Iterable[ty.Tuple[int, str]], known: ty.Set[int]
) -> ty.Iterator[ty.Tuple[int, int]]:
    """Map each (taxid, lineage) to its deepest self-or-ancestor with Dfam families."""
    rows = list(taxonomy)
    # rnc_taxonomy lineages end with the taxon's own name, so a prefix names an ancestor
    by_lineage = {lineage: taxid for taxid, lineage in rows}
    for taxid, lineage in rows:
        mapped = ROOT
        if taxid in known:
            mapped = taxid
        else:
            names = lineage.split("; ")
            for end in range(len(names) - 1, 0, -1):
                ancestor = by_lineage.get("; ".join(names[:end]))
                if ancestor in known:
                    mapped = ancestor
                    break
        yield taxid, mapped


def write_map(taxonomy: Path, tree: Path, output: Path):
    with tree.open("r") as handle:
        known = dfam_taxa(handle)
    with taxonomy.open("r") as handle:
        rows = (
            (int(t), lineage)
            for t, lineage in csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        )
        with output.open("w") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerows(map_taxa(rows, known))


def split(raw: Path, mapping: Path, chunk_size: int, output: Path):
    """Write query results as FASTA files of chunk_size sequences, named <dfam taxon>-<n>.fasta."""
    with mapping.open("r") as handle:
        to_dfam = {
            t: d for t, d in csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        }

    grouped: ty.Dict[str, ty.List[ty.Tuple[str, str]]] = {}
    with raw.open("r") as handle:
        for line in handle:
            entry = json.loads(line)
            taxon = to_dfam.get(entry["id"].rsplit("_", 1)[1], str(ROOT))
            grouped.setdefault(taxon, []).append((entry["id"], entry["sequence"]))

    output.mkdir(parents=True, exist_ok=True)
    for taxon, entries in grouped.items():
        for n, start in enumerate(range(0, len(entries), chunk_size)):
            with (output / f"{taxon}-{n}.fasta").open("w") as out:
                for urs_taxid, sequence in entries[start : start + chunk_size]:
                    out.write(f">{urs_taxid}\n{sequence}\n")
