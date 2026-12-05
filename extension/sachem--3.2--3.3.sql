-- complain if script is sourced in psql, rather than via ALTER EXTENSION
\echo Use "ALTER EXTENSION sachem UPDATE TO '3.3'" to load this file. \quit


-- An index of the access method keeps its Lucene files in the pages of its relation, which makes them part of the log,
-- of backups and of standbys like any other index, whereas the indexes of the earlier versions kept them in directories
-- of the data directory, which this version does not read: they are built anew. A vacuum of their tables removes the
-- directories then. An index that the role updating the extension may not build anew is left to the owner of its
-- table, who builds it by REINDEX; it cannot be searched until then.
DO $$
DECLARE
    old regclass;
BEGIN
    FOR old IN SELECT cls.oid::regclass FROM pg_catalog.pg_class AS cls
            JOIN pg_catalog.pg_am AS am ON am.oid = cls.relam
            WHERE am.amname = 'sachem' AND cls.relkind = 'i'
            ORDER BY cls.oid
    LOOP
        BEGIN
            EXECUTE format('REINDEX INDEX %s', old);
        EXCEPTION WHEN insufficient_privilege THEN
            RAISE WARNING 'index % has to be built anew by REINDEX', old;
        END;
    END LOOP;
END
$$;
