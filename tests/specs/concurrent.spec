# An index built concurrently gets the rows that other transactions add while it is built. The row of s3 is added
# while the index is not ready for inserts yet and committed after the index has been built without it, so the
# validation of the index (validate_index) adds it, as a row of another transaction. CREATE INDEX CONCURRENTLY waits
# for s1 before it builds the index and for s3 before it validates it.

setup
{
    DO $$ BEGIN
        IF (SELECT extnamespace::regnamespace::text FROM pg_extension WHERE extname = 'sachem') <> 'sachem' THEN
            CREATE SCHEMA IF NOT EXISTS sachem;
            ALTER EXTENSION sachem SET SCHEMA sachem;
        END IF;
    END $$;
    CREATE TABLE concurrent (id int PRIMARY KEY, molfile text);
    INSERT INTO concurrent VALUES (1, 'c1ccccc1');
}

teardown
{
    DROP TABLE concurrent;
}

session s1
step s1_insert { BEGIN; INSERT INTO concurrent VALUES (2, 'c1ccccc1O'); }
step s1_commit { COMMIT; }

session s2
step s2_build { CREATE INDEX CONCURRENTLY concurrent_index ON concurrent USING sachem (molfile) INCLUDE (id); }
step s2_search
{
    SET enable_seqscan = off;
    SELECT id FROM concurrent WHERE molfile OPERATOR(sachem.@>) sachem.substructure_query('c1ccccc1') ORDER BY id;
}
step s2_reindex { REINDEX INDEX CONCURRENTLY concurrent_index; }

session s3
step s3_insert { BEGIN; INSERT INTO concurrent VALUES (3, 'c1ccccc1N'); }
step s3_commit { COMMIT; }
step s3_insert2 { BEGIN; INSERT INTO concurrent VALUES (4, 'c1ccccc1Cl'); }

permutation s1_insert s2_build s3_insert s1_commit s3_commit s2_search

# REINDEX CONCURRENTLY validates its new index the same way: the row of s3 comes while it waits for s1
permutation s2_build s1_insert s2_reindex s3_insert2 s1_commit s3_commit s2_search
