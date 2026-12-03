SET work_mem = '512MB';
SET hash_mem_multiplier = 2;
SET enable_nestloop = off;
SET max_parallel_workers_per_gather = 0;

-- Writes id_mapping.tsv rows directly: URS, database, accession, taxid,
-- rna_type, gene. The FROM/WHERE (and so the plan and the load on the
-- database) is the one the old JSON-producing query used; only the select
-- list changed.
--
-- Plain TSV: CSV mode with a quote character that never occurs, after tabs
-- and line breaks in the free-text columns become spaces, so no field is
-- quoted or escaped. NULLIF keeps an empty string unquoted too (CSV mode
-- quotes a non-NULL value that matches the NULL string '').
COPY (
SELECT
    xref.urs,
    CASE db.descr WHEN 'PDBE' THEN 'PDB' ELSE db.descr END,
    NULLIF(translate(
        CASE
            WHEN db.descr = 'PDBE' THEN acc.external_id || '_' || acc.optional_id
            -- ENSEMBL_CODING: an mRNA and its UTRs share one ENST id
            WHEN db.descr IN ('HGNC', 'ENA', 'ENSEMBL_CODING') THEN xref.ac
            WHEN db.descr = 'TAIR' THEN acc.gene
            ELSE acc.external_id
        END, E'\t\r\n', '   '), ''),
    xref.taxid,
    NULLIF(translate(pre.rna_type, E'\t\r\n', '   '), ''),
    NULLIF(translate(
        CASE
            WHEN db.descr = 'ENA' AND pre.rna_type = 'piRNA' THEN acc.product
            WHEN db.descr IN ('MIRBASE', 'ENSEMBL') THEN acc.optional_id
            -- <acc>[.version]:<start>..<stop>:..., the version dropped when it
            -- has two or more digits, as <acc>/<start>-<stop>
            WHEN db.descr = 'RFAM' AND pre.rna_type = 'pre_miRNA' THEN
                regexp_replace(split_part(xref.ac, ':', 1), '\.\d\d+$', '')
                || '/' || split_part(split_part(xref.ac, ':', 2), '..', 1)
                || '-' || substr(
                    split_part(xref.ac, ':', 2),
                    strpos(split_part(xref.ac, ':', 2), '..') + 2
                )
            WHEN db.descr = 'TAIR' THEN acc.external_id
            ELSE acc.gene
        END, E'\t\r\n', '   '), '')
FROM xref
join rnc_accessions acc on acc.accession = xref.ac
join rnc_database db on db.id = xref.dbid
join rnc_rna_precomputed pre on pre.urs_taxid = xref.urs_taxid
where
    xref.deleted = 'N'
    AND right(xref.urs, 1) = ANY (string_to_array(:'chunk', ','))
) TO STDOUT WITH (FORMAT csv, DELIMITER E'\t', QUOTE E'\x01')
