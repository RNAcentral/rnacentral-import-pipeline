SELECT
  todo.id,
  rm.has_repeats
FROM precompute_urs_taxid todo
LEFT JOIN repeatmasker_results rm
  ON rm.urs_taxid = todo.urs_taxid
WHERE (:min IS NULL OR todo.id BETWEEN :min AND :max)
ORDER BY todo.precompute_urs_id, todo.id
