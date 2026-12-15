import logging
import os
from pathlib import Path
from typing import List, Union

import polars as pl

from rnacentral_pipeline.databases.helpers import phylogeny as phy

NCBI_TAXON = "http://purl.obolibrary.org/obo/NCBITaxon_"


def parse_condensed_sdrf(path: Union[str, Path]) -> pl.DataFrame:
    """
    Parse a condensed SDRF file and return a polars DataFrame.

    A condensed SDRF file has 7 columns, but the last is often not delimited correctly,
    making it tricky to read with the polars default CSV reader.
    Therefore, manually parse the file into 6 series objects (one column seems to
    always be null) and construct a dataframe from them.

    Args:
        path: Path to the SDRF file

    Returns:
        A polars DataFrame containing the parsed SDRF data
    """
    logging.info(f"Loading sdrf data from {path}")

    # Read the file
    with open(path, "r") as file:
        content = file.read()

    # Parse lines and split by tabs
    part_parsed: List[List[str]] = [
        line.strip().split("\t") for line in content.splitlines()
    ]

    if len(part_parsed) == 0:
        raise ValueError(f"SDRF file {path} contained no data")
    # Initialize empty lists for each column
    exp_name_data = []
    assay_name_data = []
    feat_class_data = []
    feat_type_data = []
    feat_value_data = []
    ontology_data = []

    # Column 2 holds the array design (blank for RNA-seq); some files (e.g. E-GEOD-30352) omit it
    for line in part_parsed:
        if line[2] in ("characteristic", "factor"):
            line.insert(1, "")
        exp_name_data.append(line[0])
        assay_name_data.append(line[2])  # remember line[1] will be empty
        feat_class_data.append(line[3])
        feat_type_data.append(line[4])
        feat_value_data.append(line[5])
        ontology = line[6] if len(line) == 7 else None
        if ontology is None and line[4] == "organism":
            # Some experiments name the organism without an NCBI taxon; without one they are skipped
            try:
                ontology = f"{NCBI_TAXON}{phy.taxid(line[5])}"
            except (phy.UnknownTaxonId, phy.FailedTaxonId):
                logging.warning("No taxid for organism %s in %s", line[5], line[0])
        ontology_data.append(ontology)

    # Create the DataFrame with all series
    df = pl.DataFrame(
        {
            "exp_name": exp_name_data,
            "assay_name": assay_name_data,
            "feat_class": feat_class_data,
            "feat_type": feat_type_data,
            "feat_value": feat_value_data,
            "ontology": ontology_data,
        }
    )

    return df
