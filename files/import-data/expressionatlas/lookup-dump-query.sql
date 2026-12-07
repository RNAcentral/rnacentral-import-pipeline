CREATE TEMP TABLE taxids_to_fetch (
  taxid bigint PRIMARY KEY
);

\copy taxids_to_fetch FROM 'taxids_to_fetch';

-- Keep the SELECT/ANALYZE status lines out of the CSV written to stdout
\set QUIET on

-- EA labels samples by species where we may hold a subspecies or strain, or the reverse
CREATE TEMP TABLE taxid_map AS
SELECT taxid AS ea_taxid, taxid FROM taxids_to_fetch
UNION
SELECT ea.id, ours.id
FROM taxids_to_fetch
JOIN rnc_taxonomy ea ON ea.id = taxids_to_fetch.taxid
JOIN rnc_taxonomy ours
  ON starts_with(ours.lineage, ea.lineage || '; ')
  OR (ours.rank = 'species' AND starts_with(ea.lineage, ours.lineage || '; '));

-- Without stats the planner guesses billions of rows and sorts every xref
ANALYZE taxid_map;


COPY(
  SELECT xref.urs || '_' || xref.taxid as urs_taxid,
    xref.taxid as taxid,
    taxid_map.ea_taxid,
    -- EA names worm genes by WBGene, which WormBase keeps in external_id
    -- PomBase ids contain dots (SPATRNAALA.01), so only strip Ensembl versions
    CASE WHEN rnc_database.descr = 'WORMBASE' THEN external_id
      WHEN rnc_database.descr = 'POMBASE' THEN gene
      ELSE split_part(gene, '.', 1)
    END as gene,
    external_id,
    gene_synonym ,
    optional_id,
    rnc_accessions.description,
    seq_version,
    rna_type,
    COALESCE(seq_short, seq_long) as seq
  FROM rna
  JOIN xref
  ON xref.urs = rna.urs
  join rnc_accessions
  ON xref.ac = rnc_accessions.accession
  JOIN rnc_database
  ON rnc_database.id = xref.dbid
  JOIN taxid_map
  ON taxid_map.taxid = xref.taxid

  WHERE xref.deleted = 'N'
  AND upper(rnc_database.descr) IN (
    'ENSEMBL',
    'ENSEMBL_PLANTS',
    'ENSEMBL_METAZOA',
    'ENSEMBL_PROTISTS',
    'ENSEMBL_FUNGI',
    'ENSEMBL_GENCODE',
    'FLYBASE',
    'WORMBASE',
    'POMBASE'
  )
  AND (
    gene <> ''
    OR
    external_id <> ''
    OR
    gene_synonym <> ''
    OR optional_id <> ''
  )


  ) TO STDOUT CSV HEADER
