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
  and (
    (
      pre.rna_type = 'rRNA'
      and (
        pre.databases ilike '%RDP%'
        or pre.databases ilike '%Ensembl%'
        or pre.databases ilike '%RefSeq%'
        or pre.databases ilike '%PDBe%'
        or pre.databases ilike '%FlyBase%'
        or pre.databases ilike '%MGI%'
        or pre.databases ilike '%PomBase%'
        or pre.databases ilike '%HGNC%'
        or pre.databases ilike '%SGD%'
        or pre.databases ilike '%RGD%'
        or pre.databases ilike '%TAIR%'
        or pre.databases ilike '%WormBase%'
      )
    )
    -- Generically labelled sequences with a hit to a whitelisted rRNA model.
    -- Keep this list and the type list in sync with all-except-rrna.sql
    -- (and with EXPECTED_MATCHES["rRNA"] in precompute/qa/missing_rfam_match.py)
    or (
      pre.rna_type in ('ncRNA', 'misc_RNA')
      and exists (
        select 1
        from rfam_model_hits hits
        where hits.urs = pre.urs
          and hits.rfam_model_id in (
            'RF00001',  -- 5S ribosomal RNA
            'RF00002',  -- 5.8S ribosomal RNA
            'RF00177',  -- Bacterial small subunit ribosomal RNA
            'RF01959',  -- Archaeal small subunit ribosomal RNA
            'RF01960',  -- Eukaryotic small subunit ribosomal RNA
            'RF02540',  -- Archaeal large subunit ribosomal RNA
            'RF02541',  -- Bacterial large subunit ribosomal RNA
            'RF02542',  -- Microsporidia small subunit ribosomal RNA
            'RF02543',  -- Eukaryotic large subunit ribosomal RNA
            'RF02547'   -- mito 5S RNA
          )
      )
    )
  )
) TO STDOUT;
