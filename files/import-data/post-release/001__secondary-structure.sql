\timing

BEGIN;

-- Production's rnc_secondary_structure has no unique index and no id default, so
-- an upsert cannot work: skip pairs already present and number new rows here.
INSERT INTO rnc_secondary_structure (
    id,
    rnc_accession_id,
    secondary_structure,
    md5
) (
select
    (select coalesce(max(id), 0) from rnc_secondary_structure)
        + row_number() over (order by load.rnc_accession_id, load.md5),
    load.rnc_accession_id,
    load.secondary_structure,
    load.md5
from (
    select distinct rnc_accession_id, secondary_structure, md5
    from load_rnc_secondary_structure
) load
where not exists (
    select 1
    from rnc_secondary_structure existing
    where existing.rnc_accession_id = load.rnc_accession_id
      and existing.md5 = load.md5
)
);

drop table load_rnc_secondary_structure;

COMMIT;
