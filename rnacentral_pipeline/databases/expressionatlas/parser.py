# -*- coding: utf-8 -*-

"""
Copyright [2009-current] EMBL-European Bioinformatics Institute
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
import logging
import operator as op
import pathlib
import typing as ty

import polars as pl

from rnacentral_pipeline.databases import data
from rnacentral_pipeline.databases.expressionatlas import sdrf

from . import helpers

LOGGER = logging.getLogger(__name__)


def gene_names(data):
    # Only a name that labels one gene in the file can stand in for its id
    if "Gene Name" not in data.columns:
        return pl.DataFrame(schema={"gene_name": pl.Utf8, "GeneID": pl.Utf8})
    return (
        data.select(gene_name=pl.col("Gene Name").cast(pl.Utf8), GeneID="GeneID")
        .drop_nulls()
        .filter(pl.len().over("gene_name") == 1)
    )


def link(lookup, taxids, found, names):
    # A hit keeps the lookup value it matched (id or symbol) as key, and EA's id as gene
    lookup_data = pl.scan_csv(lookup).join(
        taxids.lazy(), left_on="ea_taxid", right_on="taxid"
    )
    found = found.lazy()
    by_id = (
        lookup_data.select("urs_taxid", key="gene")
        .drop_nulls("key")
        .unique()
        .join(found, left_on="key", right_on="GeneID")
        .with_columns(gene=pl.col("key"))
    )
    by_name = (
        lookup_data.select("urs_taxid", key="gene_name")
        .drop_nulls("key")
        .unique()
        .join(names.lazy(), left_on="key", right_on="gene_name")
        .join(found, on="GeneID")
        .rename({"GeneID": "gene"})
    )
    columns = ["urs_taxid", "experiment", "key", "gene"]
    return pl.concat([by_id.select(columns), by_name.select(columns)]).collect(
        streaming=True
    )


def parse_differential(analytics, sdrf_path, lookup):
    """
    Join the analytics against the lookup to get only rows for genes we care about

    Analytics is filtered by:
    - non null p-value. Note the non-strict cast to coerce NA into null
    - log2foldchange >= 1
    """
    analytics_data = (
        pl.read_csv(
            analytics,
            separator="\t",
            null_values=["NA"],
            infer_schema=None,
        )
        .with_columns(pl.selectors.contains("p-value").cast(pl.Float32, strict=False))
        .with_columns(
            pl.selectors.contains("log2foldchange").cast(pl.Float32, strict=False)
        )
    )
    if "Gene.ID" in analytics_data.columns:
        analytics_data = analytics_data.rename({"Gene.ID": "GeneID"})
    if "Gene ID" in analytics_data.columns:
        analytics_data = analytics_data.rename({"Gene ID": "GeneID"})
    if analytics_data.height == 0:
        raise ValueError(f"Analytics data for {analytics} was empty, abort parsing")
    names = gene_names(analytics_data)
    analytics_data = (
        analytics_data.filter(
            pl.any_horizontal(pl.selectors.contains("p-value").is_not_null())
        )
        .filter(pl.any_horizontal(pl.selectors.contains("p-value").lt(0.05)))
        .filter(pl.any_horizontal(pl.selectors.contains("log2foldchange").abs().ge(1)))
        .with_columns(experiment=pl.lit(analytics.parent.parts[-1]))
    )

    analytics_data = analytics_data.select(["GeneID", "experiment"])

    sdrf_data = sdrf.parse_condensed_sdrf(sdrf_path)

    organisms = (
        sdrf_data.filter(pl.col("feat_type") == "organism").select("ontology").unique()
    )
    ## We need the organism to be annotated to an ontology
    if organisms.filter(pl.col("ontology").is_not_null()).is_empty():
        raise ValueError(
            f"No organisms found in {sdrf_path}, cannot parse differential data"
        )
    ## check that we actually have some NCBI taxa
    organisms = organisms.filter(pl.col("ontology").str.contains("NCBI"))
    if organisms.height == 0:
        raise ValueError(
            f"No NCBI taxa found in {sdrf_path}, cannot parse differential data"
        )
    taxids = organisms.with_columns(
        taxid=pl.col("ontology").str.split("NCBITaxon_").list.last().cast(pl.Int64)
    ).select("taxid")

    return link(lookup, taxids, analytics_data, names)


def parse_baseline(tpms, sdrf_path, lookup):
    """
    Parse and filter the baseline tpms file, then get the genes we care about

    - tpms is parsed to get to a median tpm from a lit of replicates (like 1,2,3,4,5 )
    - Then we filter to only keep things with median > 0.5
    - Then join against the lookup table for things with this taxid to extract gene-experiment-urs linkage
    - Return dataframe with only necessary fields

    """

    tpms_data = pl.read_csv(
        tpms,
        separator="\t",
        null_values=["NA"],
    )
    if "Gene ID" in tpms_data.columns:
        tpms_data = tpms_data.rename({"Gene ID": "GeneID"})
    names = gene_names(tpms_data)
    tpms_data = (
        tpms_data.with_columns(
            pl.selectors.matches(r"^g\d+")
            .str.split(",")
            .list.eval(pl.element().cast(pl.Float64))
        )
        .with_columns(pl.selectors.matches(r"^g\d+").list.median())
        .filter(pl.any_horizontal(pl.selectors.matches(r"^g\d+").gt(0.5)))
        .with_columns(experiment=pl.lit(tpms.parent.parts[-1]))
    )

    tpms_data = tpms_data.select(["GeneID", "experiment"])

    sdrf_data = sdrf.parse_condensed_sdrf(sdrf_path)

    organisms = (
        sdrf_data.filter(pl.col("feat_type") == "organism").select("ontology").unique()
    )
    if organisms.filter(pl.col("ontology").is_not_null()).is_empty():
        raise ValueError(
            f"No organisms found in {sdrf_path}, cannot parse differential data"
        )
    ## check that we actually have some NCBI taxa
    organisms = organisms.filter(pl.col("ontology").str.contains("NCBI"))
    if organisms.height == 0:
        raise ValueError(
            f"No NCBI taxa found in {sdrf_path}, cannot parse differential data"
        )
    taxids = organisms.with_columns(
        taxid=pl.col("ontology").str.split("NCBITaxon_").list.last().cast(pl.Int64)
    ).select("taxid")

    return link(lookup, taxids, tpms_data, names)


def parse(handle, lookup):
    """
    Process the jsonlines output from Rust into entries.

    The jsonlines output is already grouped by geneID and urs taxid so this
    should give us the transcript level linkage we're after without any further
    processing.
    """
    ## An RNA can reach one EA gene by id and by name, so pool experiments per gene
    found = pl.scan_ndjson(handle)
    experiments = found.group_by(["urs_taxid", "gene"]).agg(
        pl.col("experiment").unique().sort()
    )

    ## Hits name the lookup row they matched by key: its gene id, or its symbol
    ## Rows with neither were matched only on synonyms and never become entries
    ## A row repeats once per EA taxid it answers to, so drop that before joining
    lookup_data = (
        pl.scan_csv(lookup)
        .with_columns(key=pl.coalesce("gene", "gene_name"))
        .drop_nulls("key")
        .drop("ea_taxid", "gene", "gene_name")
        .unique()
    )
    ## The entry takes EA's gene id from the hit, even when matched by symbol
    ## One entry per RNA and gene, taking the row matched by id for its description
    hits = (
        found.select("urs_taxid", "key", "gene")
        .unique()
        .join(lookup_data, on=["urs_taxid", "key"], how="inner")
        .sort(pl.col("key") != pl.col("gene"), "description", nulls_last=True)
        .unique(["urs_taxid", "gene"], keep="first", maintain_order=True)
        .join(experiments, on=["urs_taxid", "gene"])
        .collect(streaming=True)
    )
    LOGGER.info("Parsed %s hits", hits.height)
    for hit in hits.iter_rows(named=True):
        yield helpers.as_entry(hit)
