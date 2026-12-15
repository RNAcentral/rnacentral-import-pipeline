COPY (
-- Grouped by taxid so the by-species split can stream the result without sorting it.
-- urs_taxid is rnc_rna_precomputed's primary key and every precomputed row comes
-- from an xref, so this needs no xref join and no de-duplication.
SELECT
    json_build_object(
      'id', pre.urs_taxid,
      -- json2fasta writes the description as-is, so no newlines in a FASTA header.
      'description', translate(pre.description, E'\n\r', '  '),
      'sequence', COALESCE(rna.seq_short, rna.seq_long)
    )
FROM rnc_rna_precomputed pre
JOIN rna ON rna.urs = pre.urs
WHERE
    pre.is_active = true
ORDER BY pre.taxid, pre.urs_taxid
) TO STDOUT
