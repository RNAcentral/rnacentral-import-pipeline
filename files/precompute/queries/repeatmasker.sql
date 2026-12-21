SELECT
  todo.id,
  -- ponytail: fixed 50% coverage cutoff for the from_repetitive_region QA flag;
  -- tune once flag rates are checked on real data. Any hit still sets the
  -- has_repetitive_region search field (search-export/parts/repeatmasker.sql).
  rm.repeat_coverage >= 0.5 AS has_repeats
FROM precompute_urs_taxid todo
LEFT JOIN repeatmasker_results rm
  ON rm.urs_taxid = todo.urs_taxid
WHERE (:min IS NULL OR todo.id BETWEEN :min AND :max)
ORDER BY todo.precompute_urs_id, todo.id
