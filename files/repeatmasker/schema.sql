-- One-off migration: create the RepeatMasker results table and its load tables.
--
-- Run this once before the analyze/repeatmasker, precompute and search-export
-- pipelines so the repeatmasker search part and the precompute QA query can join
-- repeatmasker_results even before RepeatMasker has populated any rows. The
-- results post-load also creates it (IF NOT EXISTS), so re-running is harmless.
--
-- The load_* staging tables are also in files/schema/create_load.sql, but that
-- is not re-applied to an existing database, and load-parquet/pgloader need
-- them to exist before loading.
CREATE TABLE IF NOT EXISTS repeatmasker_results (
  urs_taxid TEXT PRIMARY KEY,
  has_repeats bool,
  repeat_coverage float,
  repeat_count integer
);

CREATE UNLOGGED TABLE IF NOT EXISTS load_repeatmasker (
  urs_taxid TEXT not null,
  has_repeats bool not null,
  repeat_coverage float not null,
  repeat_count integer not null
);

CREATE UNLOGGED TABLE IF NOT EXISTS load_repeatmasker_features (
  urs TEXT NOT NULL,
  taxid int not null,
  start_index int not null,
  stop_index int not null,
  metadata jsonb not null
);
