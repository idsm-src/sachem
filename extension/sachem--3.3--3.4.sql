-- complain if script is sourced in psql, rather than via ALTER EXTENSION
\echo Use "ALTER EXTENSION sachem UPDATE TO '3.4'" to load this file. \quit


-- Version 3.4 keeps no indexes of the configuration, only those of the access method (CREATE INDEX ... USING sachem):
-- the tables of the configuration and the functions that managed its indexes are gone. A database that still has an
-- index of the configuration is refused, as the update would leave its audit triggers and its files behind; remove_index
-- of version 3.3 removes such an index with its triggers and files. The directories in which the earlier versions kept
-- the files of their indexes ($PGDATA/sachem, $PGDATA/sachem_indexes) are no longer used and may be removed then.
DO $$
BEGIN
    IF EXISTS (SELECT FROM configuration) THEN
        RAISE EXCEPTION 'the database has indexes of the configuration of sachem, which version 3.4 does not keep'
            USING HINT = 'Replace them by indexes of the access method and remove them by remove_index before the update.';
    END IF;
END
$$;

DROP FUNCTION remove_index(varchar);
DROP FUNCTION add_index(varchar, varchar, varchar, varchar, varchar, int, int, int, float8);
DROP FUNCTION create_audit_function(varchar);
DROP FUNCTION cleanup(varchar);
DROP FUNCTION sync_data(varchar, boolean, boolean, boolean);

DROP TABLE compound_errors;
DROP TABLE compound_audit;

-- the configuration was dumped with the database, which the extension forgets as it gives the table up
ALTER EXTENSION sachem DROP SEQUENCE configuration_id_seq;
ALTER EXTENSION sachem DROP TABLE configuration;
DROP TABLE configuration;
