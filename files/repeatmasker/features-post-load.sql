DELETE FROM rnc_sequence_features features
USING load_repeatmasker_features regions
WHERE
  regions.urs = features.urs
  AND regions.taxid = features.taxid
  AND features.feature_name = 'repeatmasker_region';

INSERT INTO rnc_sequence_features (
  urs,
  taxid,
  "start",
  "stop",
  feature_name,
  metadata
) (
SELECT
  urs,
  taxid,
  start_index,
  stop_index,
  'repeatmasker_region',
  metadata
FROM load_repeatmasker_features
)
ON CONFLICT (urs, taxid, accession, start, stop, feature_name) DO UPDATE
SET
  metadata = excluded.metadata;
