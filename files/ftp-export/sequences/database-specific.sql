-- Every active sequence once, as `<dbid,dbid,...>\t<json>` with the expert databases
-- (xref.dbid) holding a live xref to it, for bin/split-by-database.py to fan out
-- into one file per dbid. One pass replaces one scan of rnc_rna_precomputed per
-- database; names are attached to the dbids afterwards (databases.sql).
COPY (
WITH live AS (
    SELECT urs_taxid, string_agg(DISTINCT dbid::text, ',') AS dbids
    FROM xref
    WHERE deleted = 'N'
    GROUP BY urs_taxid
)
SELECT
    live.dbids,
    json_build_object(
      'id', pre.urs_taxid,
      -- json2fasta writes the description as-is, so no newlines in a FASTA header.
      'description', translate(pre.description, E'\n\r', '  '),
      'sequence', COALESCE(rna.seq_short, rna.seq_long)
    )
FROM rnc_rna_precomputed pre
JOIN live ON live.urs_taxid = pre.urs_taxid
JOIN rna ON rna.urs = pre.urs
WHERE
    pre.is_active = true
ORDER BY pre.urs_taxid
) TO STDOUT
