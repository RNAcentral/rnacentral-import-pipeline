COPY (
SELECT
  json_build_object(
    'id', pre.urs_taxid,
    'sequence', COALESCE(rna.seq_short, rna.seq_long)
  )
FROM rnc_rna_precomputed pre
JOIN rna
ON rna.urs = pre.urs
WHERE
  pre.is_active = true
  and pre.taxid is not null
  and pre.rna_type != 'rRNA'
  -- These go to the rRNA shard instead; keep in sync with whitelist-rrna.sql
  and not (
    pre.rna_type in ('ncRNA', 'misc_RNA')
    and exists (
      select 1
      from rfam_model_hits hits
      where hits.urs = pre.urs
        and hits.rfam_model_id in (
          'RF00001', 'RF00002', 'RF00177', 'RF01959', 'RF01960',
          'RF02540', 'RF02541', 'RF02542', 'RF02543', 'RF02547'
        )
    )
  )
) TO STDOUT;
