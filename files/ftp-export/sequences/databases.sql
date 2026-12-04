-- dbid -> display name, to name the per-dbid dumps of database-specific.sql.
COPY (
select
  id,
  display_name
from rnc_database
) TO STDOUT CSV
