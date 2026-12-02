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

import collections as coll
import functools
import gc
import itertools as it
import logging

import attr
from attr.validators import instance_of as is_a
from attr.validators import optional

from rnacentral_pipeline.databases import data
from rnacentral_pipeline.databases.helpers import phylogeny as phy
from rnacentral_pipeline.databases.helpers import publications as pub

LOGGER = logging.getLogger(__name__)


class UnexpectedCoordinates(Exception):
    """
    Raised if we get coordinates to store but we do not know what the coordinate
    system used is.
    """

    pass


@attr.s()
class Context(object):
    database = attr.ib(validator=is_a(str))
    coordinate_system = attr.ib(validator=optional(is_a(data.CoordinateSystem)))


def secondary_structure(record):
    """
    Fetches the secondary structure, if any, of the given JSON schema entry.
    """

    dot_bracket = record.get("secondary_structure", None)
    if dot_bracket:
        return data.SecondaryStructure(dot_bracket=dot_bracket)
    return _EMPTY_STRUCTURE


_EMPTY_STRUCTURE = data.SecondaryStructure.empty()


def xrefs(record):
    """
    Fetches the cross references between this sequence and any other known
    databases.
    """

    grouped = coll.defaultdict(list)
    for xref in record.get("crossReferenceIds", []):
        dbid, accession = xref.split(":", 1)
        grouped[dbid].append(accession)
    return dict(grouped)


def taxid(entry):
    """
    Gets the NCBI taxon id as an integer.
    """

    base, tid = entry["taxonId"].split(":", 1)
    assert base == "NCBITaxon"
    try:
        return int(tid)
    except ValueError:
        raise phy.FailedTaxonId(tid)


def as_exon(exon, context):
    """
    Turn a raw exon into one we can store in the rnc_coordinates table.
    """

    start_fix = 0
    stop_fix = 0
    if context.database == "MIRBASE":
        start_fix = 1
        stop_fix = 1

    return data.Exon(
        start=int(exon["startPosition"]) + start_fix,
        stop=int(exon["endPosition"]) + stop_fix,
    )


def as_region(region, context):
    """
    Turn a raw region in the JSON document into a SequenceRegion object.
    """

    exons = region["exons"]
    chromosome = exons[0]["chromosome"]
    if chromosome.startswith("chr"):
        chromosome = chromosome[3:]

    return data.SequenceRegion(
        chromosome=chromosome,
        strand=exons[0]["strand"],
        exons=[as_exon(e, context) for e in exons],
        assembly_id=region["assembly"],
        coordinate_system=context.coordinate_system,
    )


def regions(entry, context):
    """
    Get all genomic locations this record is in.
    """

    result = []
    for region in entry.get("genomeLocations", []):
        if not region.get("exons", None):
            continue

        if not context.coordinate_system:
            raise UnexpectedCoordinates(region)

        result.append(as_region(region, context))
    return result


def gene_info(_):
    """
    Extract the gene level information from the given record if present.
    """
    pass


def references(record):
    """
    Get a list of all References in this record.
    """
    return [pub.reference(r) for r in record.get("publications", [])]


def external_id(record):
    """
    Extract the external id for the record.
    """

    _, eid = record["primaryId"].split(":", 1)
    return eid


def species(ncrna):
    return phy.species(taxid(ncrna))


def common_name(ncrna):
    return phy.common_name(taxid(ncrna))


def add_organism_preifx(ncrna, suffix):
    """
    Add a the 'species (common name)' prefix to a generic suffix. This is
    commonly used to build nice descriptions.
    """

    taxon_id = ncrna["taxonId"]
    if type(taxon_id) is str:
        return _organism_prefix(taxon_id) + " " + suffix
    return _organism_prefix.__wrapped__(taxon_id) + " " + suffix


@functools.lru_cache(maxsize=None)
def _organism_prefix(taxon_id):
    entry = {"taxonId": taxon_id}
    prefix = species(entry)
    name = common_name(entry)
    if name:
        prefix += " (%s)" % name
    return prefix


def features(record):
    guided = [r for r in record.get("relatedSequences", []) if r.get("modifications")]
    if not record.get("sequenceFeatures", None) and not guided:
        return []
    features = []
    provider = record.get("database")
    if provider is None and "primaryId" in record:
        if ":" not in record["primaryId"]:
            raise ValueError(
                f"Invalid primaryId format (expected PREFIX:ID): {record['primaryId']}"
            )
        provider = record["primaryId"].split(":", 1)[0]
    if provider is None:
        raise ValueError("Missing provider: expected database or primaryId prefix")

    def modification_features(modifications, target=None):
        if not isinstance(modifications, list):
            LOGGER.warning(
                "Skipping sequence feature modifications due to unexpected type %s",
                type(modifications),
            )
            return

        for raw in modifications:
            if not isinstance(raw, dict):
                LOGGER.warning(
                    "Skipping sequence modification due to unexpected type %s",
                    type(raw),
                )
                continue

            position = raw.get("index", None)
            if position is None:
                LOGGER.warning("Skipping sequence modification due to missing index")
                continue

            modification = raw.get("shortName", None)
            if modification is None:
                LOGGER.warning(
                    "Skipping sequence modification due to missing shortName"
                )
                continue

            position = int(position)
            metadata = {
                "modification": str(modification),
                "index": position,
                "RNAmodsCode": raw.get("RNAmodsCode"),
                "fullName": raw.get("fullName"),
            }
            if target:
                metadata["target"] = target
            features.append(
                data.SequenceFeature(
                    name="modification",
                    feature_type="modification",
                    location=[position, position + 1],
                    sequence=str(modification),
                    provider=provider,
                    metadata=metadata,
                )
            )

    for key, feature in record.get("sequenceFeatures", {}).items():
        if key == "modifications":
            modification_features(feature)
            continue

        ## Skip sequence features that do not have the required metadata
        if not isinstance(feature, dict):
            LOGGER.warning(
                f"Skipping sequence feature {key} due to unexpected type {type(feature)}"
            )
            continue
        ## Skip sequence features that don't have the required fields
        if feature.get("indexes", None) is None:
            LOGGER.warning(
                f"Skipping sequence feature {key} due to missing indexes or sequence"
            )
            continue
        if feature.get("sequence", None) is None:
            LOGGER.warning(
                f"Skipping sequence feature {key} due to missing indexes or sequence"
            )
            continue

        features.append(
            data.SequenceFeature(
                name=key,
                feature_type=key,
                location=feature["indexes"],
                sequence=feature["sequence"],
                provider=provider,
            )
        )

    for related in guided:
        target = related["sequenceId"]
        # A position only has meaning on one exact sequence, so require a URS
        if not target.startswith("RNACENTRAL:"):
            LOGGER.warning(
                "Skipping guided modifications on %s: target must be an RNACENTRAL id",
                target,
            )
            continue
        modification_features(related["modifications"], target=target.split(":", 1)[1])
    return features


def description(ncrna):
    """
    Generate a description for the given ncrna record. This will use a series
    of choices to select a good description.
    """

    if "description" in ncrna and ncrna["description"]:
        return ncrna["description"]

    if "name" in ncrna and ncrna["name"]:
        return add_organism_preifx(ncrna, ncrna["name"])

    if "gene" in ncrna:
        raw_gene = ncrna["gene"]
        if "name" in raw_gene:
            return add_organism_preifx(ncrna, raw_gene["name"])
        if "symbol" in raw_gene:
            symbol = raw_gene["symbol"]
            db_prefix = ncrna["primaryId"].split(":", 1)[0]
            if symbol.startswith(db_prefix):
                symbol = symbol.split(":", 1)[1]
            return add_organism_preifx(ncrna, symbol)

    if "primaryId" in ncrna:
        _, pid = ncrna["primaryId"].split(":", 1)
        return add_organism_preifx(ncrna, pid)

    raise ValueError("Could not create a name for %s" % ncrna)


def gene_synonyms(ncrna):
    """
    Find all gene synonyms, if they exist.
    """
    gene = ncrna.get("gene", {})
    synonyms = gene.get("synonyms", [])
    if "symbol" in gene:
        synonyms.append(gene["symbol"])
    return synonyms


def gene(ncrna):
    """
    Get the id of the gene, if possible.
    """

    gene_id = ncrna.get("gene", {}).get("geneId", None)
    if gene_id:
        return gene_id.split(":", 1)[1]
    return None


def locus_tag(ncrna):
    """
    Get the locus tag of the gene, if present.
    """
    return ncrna.get("gene", {}).get("locusTag", None)


def optional_id(record, context):
    """
    Create an optional id for mirbase entries. This basically uses the name
    field, which will be the miRBase gene name.
    """

    if "description" in record and "name" in record and " " not in record["name"]:
        return record["name"]
    if context.database == "MIRBASE":
        return record["name"]
    return None


def related_sequences(record):
    """
    This will create a list of RelatedSequences from the given record.
    """

    sequences = []
    for related in record.get("relatedSequences", []):
        evidence = related.get("evidence", {})
        if evidence:
            # pylint: disable=star-args
            evidence = data.RelatedEvidence(**evidence)
        else:
            evidence = data.RelatedEvidence.empty()

        coordinates = []
        for coord in related.get("coordinates", []):
            coordinates.append(
                data.RelatedCoordinate(
                    start=coord["startPosition"],
                    stop=coord["endPosition"],
                )
            )

        sequences.append(
            data.RelatedSequence(
                sequence_id=related["sequenceId"],
                relationship=related["relationship"],
                coordinates=coordinates,
                evidence=evidence,
            )
        )
    return sequences


def add_related_by_gene(entries):
    """
    This will modify the related sequences so that it contains between all
    transcripts that have the same gene id.
    """

    updated = []
    for first in entries:
        updated.append(
            attr.evolve(
                first,
                related_sequences=first.related_sequences + _isoforms(first, entries),
            )
        )
    return updated


def _isoforms(first, entries):
    return [
        data.RelatedSequence(sequence_id=second.accession, relationship="isoform")
        for second in entries
        if first.accession != second.accession
    ]


def note_data(record):
    return {
        "url": record["url"],
    }


def inferred_phylogeny(record):
    return record.get("inferredPhylogeny", None)


def coordinate_system(metadata):
    default = "1-start, fully-closed"
    # LNCipedia's file declares no system but its exons are BED-style.
    if metadata.get("dataProvider") == "LNCIPEDIA":
        default = "0-start, half-open"
    system = metadata.get("genomicCoordinateSystem", default)
    if not system:
        raise ValueError("Could not find coordinate system for: %s" % metadata)
    return data.CoordinateSystem.from_name(system)


def as_entry(record, context):
    """
    Generate an Entry to import based off the database, exons and raw record.
    """
    oid = optional_id(record, context)
    pid = external_id(record)
    if len(pid) > 100:
        return None
    if oid is not None and len(oid) > 100:
        return None
    return data.Entry(
        primary_id=pid,
        accession=record["primaryId"],
        ncbi_tax_id=taxid(record),
        database=context.database,
        sequence=record["sequence"].replace("U", "T"),
        regions=regions(record, context),
        rna_type=record["soTermId"],
        url=record["url"],
        seq_version=record.get("version", "1"),
        optional_id=oid,
        description=description(record),
        note_data=note_data(record),
        xref_data=xrefs(record),
        related_sequences=related_sequences(record),
        secondary_structure=secondary_structure(record),
        references=references(record),
        organelle=record.get("localization", None),
        product=record.get("product", None),
        gene=gene(record),
        gene_synonyms=gene_synonyms(record),
        locus_tag=locus_tag(record),
        features=features(record),
        inference=inferred_phylogeny(record),
    )


def parse(raw):
    """
    Parses the given dict into a Entry object. This assumes the data is
    formatted according to version 1.0 (or equivalent) of the RNAcentral JSON
    schema.
    """

    def key(raw):
        return gene(raw) or ""

    context = Context(
        database=raw["metaData"]["dataProvider"],
        coordinate_system=coordinate_system(raw["metaData"]),
    )

    ncrnas = sorted(raw["data"], key=key)

    metadata_pubs = raw["metaData"].get("publications", [])
    metadata_refs = [pub.reference(r) for r in metadata_pubs]

    gc_was_enabled = gc.isenabled()
    for gene_id, records in it.groupby(ncrnas, gene):
        gc.disable()
        try:
            entries = _gene_entries(gene_id, records, context, metadata_refs)
        finally:
            if gc_was_enabled:
                gc.enable()
        yield from entries


def _gene_entries(gene_id, records, context, metadata_refs):
    entries = []
    for r in records:
        try:
            entry = as_entry(r, context)
            if entry is not None:
                entries.append(entry)
            else:
                LOGGER.warning("Overlong ID filtered for %s", r["primaryId"])
        except phy.UnknownTaxonId as e:
            print("Unknown taxid for %s" % r["primaryId"])
            print(f"UnknownTaxonId: {e}")
            continue
        except phy.FailedTaxonId as e:
            print("Taxid failed for %s" % r["primaryId"])
            print(f"FailingTaxonId: {e}")
            continue

    isoforms = (
        [
            data.RelatedSequence(sequence_id=e.accession, relationship="isoform")
            for e in entries
        ]
        if gene_id
        else ()
    )
    for entry in entries:
        if gene_id:
            acc = entry.accession
            entry.related_sequences.extend(
                [iso for iso in isoforms if iso.sequence_id != acc]
            )
        entry.references.extend(metadata_refs)
    return entries
