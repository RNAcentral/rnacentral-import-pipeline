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

import asyncio
import datetime as dt
import time

import pytest

from rnacentral_pipeline.databases.pdb import fetch


class FakeResponse:
    def __init__(self, payload, status_code=200):
        self._payload = payload
        self.status_code = status_code

    def raise_for_status(self):
        pass

    def json(self):
        return self._payload


def test_fetch_range_skips_docs_missing_chain_id(monkeypatch):
    """
    A PDBe search doc with no chain_id field used to crash the whole fetch
    with a KeyError - ChainInfo has nothing to build without a chain id, so
    it should be skipped instead of aborting every other doc in the batch.
    """
    payload = {
        "response": {
            "numFound": 2,
            "docs": [
                {"pdb_id": "1abc"},
                {
                    "pdb_id": "1s72",
                    "chain_id": ["9"],
                    "release_date": "2004-06-15T01:00:00Z",
                    "experimental_method": ["X-ray diffraction"],
                    "entity_id": 2,
                    "title": "some title",
                    "molecule_sequence": "ACGU",
                },
            ],
        }
    }
    monkeypatch.setattr(fetch.requests, "get", lambda url: FakeResponse(payload))

    result = asyncio.run(fetch.fetch_range("some query", 0, 1000))

    assert len(result) == 1
    assert result[0].pdb_id == "1s72"


def test_modified_residues_are_keyed_by_chain(monkeypatch):
    residue = {"chain_id": "A", "entity_id": 1, "residue_number": 10}
    payload = {"1evv": [residue]}
    monkeypatch.setattr(
        fetch.requests, "post", lambda url, **kwargs: FakeResponse(payload)
    )

    result = fetch.modified_residues(["1EVV"])

    assert result == {("1evv", "A", 1): [residue]}


def test_modified_residues_treats_not_found_as_no_modifications(monkeypatch):
    monkeypatch.setattr(
        fetch.requests, "post", lambda url, **kwargs: FakeResponse({}, status_code=404)
    )

    assert fetch.modified_residues(["1cq5"]) == {}


def test_modified_residues_sends_ids_as_form_data(monkeypatch):
    # PDBe parses an untyped POST body as JSON and rejects a plain id list
    sent = {}

    def post(url, **kwargs):
        sent.update(kwargs)
        return FakeResponse({})

    monkeypatch.setattr(fetch.requests, "post", post)

    fetch.modified_residues(["1evv"])

    assert sent["headers"]["Content-Type"] == "application/x-www-form-urlencoded"


def test_publications_sends_ids_as_form_data(monkeypatch):
    # Without this PDBe answers 422 and the CLI silently drops all references
    sent = {}

    def post(url, **kwargs):
        sent.update(kwargs)
        return FakeResponse({})

    monkeypatch.setattr(fetch.requests, "post", post)

    asyncio.run(fetch.fetch_pdbe_publications(["1evv"]))

    assert sent["headers"]["Content-Type"] == "application/x-www-form-urlencoded"


@pytest.mark.parametrize(
    "call",
    [
        fetch.modified_residues,
        lambda ids: asyncio.run(fetch.fetch_pdbe_publications(ids)),
    ],
)
def test_pdbe_posts_are_rate_limited(monkeypatch, call):
    # The old @throttle limited calls to the function, not the posts inside it
    sent_at = []

    def post(url, **kwargs):
        sent_at.append(time.monotonic())
        return FakeResponse({})

    monkeypatch.setattr(fetch.requests, "post", post)

    call([f"{i:04d}" for i in range(401)])

    gaps = [b - a for a, b in zip(sent_at, sent_at[1:])]
    assert len(sent_at) == 3
    assert min(gaps) >= 1 / fetch.PDBE_REQUESTS_PER_SECOND


def test_chains_warns_instead_of_raising_on_missing_ids(monkeypatch, caplog):
    """
    Rfam's .preview feed can name a PDB entry before PDBe's search index has
    caught up to it. That used to raise ValueError and crash the whole pdbe
    import over a handful of not-yet-indexed structures. It should warn and
    return whatever it did find instead.
    """
    found = fetch.ChainInfo(
        pdb_id="1s72",
        chain_id="9",
        release_date=dt.datetime(2004, 6, 15, hour=1),
        experimental_method="X-ray diffraction",
        entity_id=2,
        taxids=[2238],
        resolution=2.4,
        sequence="ACGU",
        title="some title",
        molecule_names=["5S ribosomal RNA"],
        molecule_type="RNA",
        organism_scientific_name="Haloarcula marismortui",
    )
    monkeypatch.setattr(fetch, "all_chains_in_pdbs", lambda _: [found])

    with caplog.at_level("WARNING"):
        result = fetch.chains({("1s72", "9"), ("9igu", "A")})

    assert result == [found]
    assert "9igu" in caplog.text


@pytest.mark.network
def test_produces_correct_data():
    chains = fetch.chains({("1S72", "9")})
    assert len(chains) == 1
    assert chains[0] == fetch.ChainInfo(
        pdb_id="1s72",
        chain_id="9",
        release_date=dt.datetime(2004, 6, 15, hour=1),
        experimental_method="X-ray diffraction",
        entity_id=2,
        taxids=[2238],
        resolution=2.4,
        sequence="UUAGGCGGCCACAGCGGUGGGGUUGCCUCCCGUACCCAUCCCGAACACGGAAGAUAAGCCCACCAGCGUUCCGGGGAGUACUGGAGUGCGCGAGCCUCUGGGAAACCCGGUUCGCCGCCACC",
        title="REFINED CRYSTAL STRUCTURE OF THE HALOARCULA MARISMORTUI LARGE RIBOSOMAL SUBUNIT AT 2.4 ANGSTROM RESOLUTION",
        molecule_names=["5S ribosomal RNA"],
        molecule_type="RNA",
        organism_scientific_name="Haloarcula marismortui",
    )


@pytest.mark.network
@pytest.mark.parametrize(
    "pdb_id,chains",
    [
        (
            "4v5d",
            {
                "AX",
                "CX",
                "DB",
                "DA",
                "CW",
                "CA",
                "BB",
                "BA",
                "AW",
                "AA",
                "CY",
                "CV",
                "AY",
                "AV",
            },
        ),
        ("1ob2", {"B"}),
        ("1ob5", {"B", "D", "F"}),
        ("1xnq", {"A", "W", "X"}),
        ("4v3p", {"L3", "S1", "L1", "S2", "L2", "S3"}),
        ("1j5e", {"A"}),
        ("157d", {"A", "B"}),
        ("1a1t", {"B"}),
        ("1cq5", {"A"}),
        ("1s72", {"0", "9"}),
        ("3t4b", {"A"}),
        ("6xrz", {"A"}),
        ("7lyj", {"A"}),
        ("7mky", {"A"}),
        ("5u3g", {"B"}),
        ("2L1V", {"A"}),
        ("6VAR", {"A"}),
        ("4Y1I", {"A", "B"}),
        ("4Y1J", {"A", "B"}),
        ("4Y1M", {"A", "B"}),
        ("7LYJ", {"A"}),
        ("7mlw", {"F"}),
    ],
)
def test_fetches_all_rna_chains_even_mrna(pdb_id, chains):
    entries = fetch.all_chains_in_pdbs([pdb_id])
    assert set(d.chain_id for d in entries) & chains
