DROP TABLE precompute_urs_accession;
DROP TABLE precompute_urs_taxid;
DROP TABLE precompute_urs;

VACUUM (ANALYZE) rnc_rna_precomputed, qa_status;
