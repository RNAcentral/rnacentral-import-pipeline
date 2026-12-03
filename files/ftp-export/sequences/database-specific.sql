COPY (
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
    AND pre.taxid is not null
    AND pre.databases ilike :'db'
ORDER BY pre.urs_taxid
) TO STDOUT
