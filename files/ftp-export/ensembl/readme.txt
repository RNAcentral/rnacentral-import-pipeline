===================================================================
RNAcentral Cross-references for Ensembl
===================================================================

This directory contains RNAcentral sequences and their cross-references in
JSON, as imported by Ensembl.

* ensembl-xref-<start>-<stop>.json.gz
    Each file is a JSON list covering one range of RNAcentral ids. Each entry
    has the fields:

    rnacentral_id  species-specific RNAcentral id
    description    name of the sequence
    sequence       the sequence
    md5            MD5 of the sequence, in lowercase
    rna_type       INSDC RNA type
    taxon_id       NCBI taxon id
    xrefs          ids of the sequence in other databases, as a list of
                   objects with the fields database and id

* example.txt
    Two entries from one file, showing the format.
