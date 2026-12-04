-- complain if script is sourced in psql, rather than via CREATE EXTENSION
\echo Use "CREATE EXTENSION sachem" to load this file. \quit


CREATE TYPE search_mode AS ENUM ('SUBSTRUCTURE', 'EXACT', 'SMARTS');
CREATE TYPE charge_mode AS ENUM ('IGNORE', 'DEFAULT_AS_UNCHARGED', 'DEFAULT_AS_ANY');
CREATE TYPE isotope_mode AS ENUM ('IGNORE', 'DEFAULT_AS_STANDARD', 'DEFAULT_AS_ANY');
CREATE TYPE radical_mode AS ENUM ('IGNORE', 'DEFAULT_AS_STANDARD', 'DEFAULT_AS_ANY');
CREATE TYPE stereo_mode AS ENUM ('IGNORE', 'STRICT');
CREATE TYPE aromaticity_mode AS ENUM ('PRESERVE', 'DETECT', 'AUTO');
CREATE TYPE tautomer_mode AS ENUM ('IGNORE', 'INCHI', 'INCHI_ALL_HYDROGENS');


CREATE TABLE configuration (
    id              SERIAL NOT NULL,
    index_name      VARCHAR NOT NULL UNIQUE CHECK (index_name ~ '^[a-zA-Z0-9_]+$'),
    schema_name     VARCHAR NOT NULL CHECK (char_length(schema_name) > 0),
    table_name      VARCHAR NOT NULL CHECK (char_length(table_name) > 0),
    id_column       VARCHAR NOT NULL CHECK (char_length(id_column) > 0),
    molfile_column  VARCHAR NOT NULL CHECK (char_length(molfile_column) > 0),
    threads         INT NOT NULL CHECK (threads > 0),
    segments        INT NOT NULL CHECK (segments > 0),
    buffered_docs   INT NOT NULL CHECK (buffered_docs >= 0),
    buffer_size     FLOAT4 NOT NULL CHECK (buffer_size >= 0),
    version         INT NOT NULL,
    PRIMARY KEY (id),
    CHECK (buffered_docs > 0 OR buffer_size > 0)
);


CREATE TABLE compound_audit (
    index                 INT NOT NULL REFERENCES configuration(id),
    id                    INT NOT NULL,
    delete                BOOLEAN NOT NULL,
    PRIMARY KEY (index, id)
);


CREATE TABLE compound_errors (
    id                    SERIAL NOT NULL,
    timestamp             TIMESTAMPTZ NOT NULL DEFAULT now(),
    index                 INT NOT NULL REFERENCES configuration(id),
    compound              INT NOT NULL,
    message               TEXT NOT NULL,
    PRIMARY KEY (id)
);


GRANT SELECT ON TABLE configuration TO PUBLIC;
GRANT SELECT ON TABLE compound_errors TO PUBLIC;


-- The log of errors quotes the compounds that an index refuses, so a role reads there only the errors of the indexes
-- whose tables it may read. The functions of the extension write the log as their owner, a superuser, whom the policy
-- does not concern.
ALTER TABLE compound_errors ENABLE ROW LEVEL SECURITY;

CREATE POLICY compound_errors_readable ON compound_errors FOR SELECT USING (EXISTS (
    SELECT 1 FROM configuration AS tbl WHERE tbl.id = compound_errors.index
        AND has_table_privilege(to_regclass(format('%I.%I', tbl.schema_name, tbl.table_name)), 'SELECT')));


-- The configuration of the indexes is dumped with the database, so that a restored audit trigger refers to an existing
-- index. The files of an index are not dumped: sync_data builds the index anew when they are missing, from all
-- compounds of its table, so neither the pending changes in compound_audit nor the log of errors are needed, as the
-- compounds that the index refuses are logged again then. The sequence of the configuration can be read by everyone,
-- as the table can: pg_dump reads it as the role that runs it, which need not be a superuser.
SELECT pg_catalog.pg_extension_config_dump('configuration', '');
SELECT pg_catalog.pg_extension_config_dump('configuration_id_seq', '');

GRANT SELECT ON SEQUENCE configuration_id_seq TO PUBLIC;


-- The functions reading an index are STABLE and those changing it VOLATILE: an IMMUTABLE function of constant arguments
-- is evaluated by the planner, so that EXPLAIN synchronized an index and a plan cached by PL/pgSQL kept the result.
-- The functions that change nothing are PARALLEL RESTRICTED: the JVM of the backend serves them, so they run in the
-- leader of a parallel query, whereas a function left PARALLEL UNSAFE keeps every query calling it from using parallel
-- workers at all.
CREATE FUNCTION "index_size"(varchar) RETURNS int AS 'MODULE_PATHNAME' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;
CREATE FUNCTION "substructure_search"(varchar, varchar, search_mode = 'SUBSTRUCTURE', charge_mode = 'DEFAULT_AS_ANY', isotope_mode = 'IGNORE', radical_mode = 'IGNORE', stereo_mode = 'IGNORE', aromaticity_mode = 'AUTO', tautomer_mode = 'IGNORE', int = -1, boolean = false, bigint = 0) RETURNS TABLE (compound int, score float4) AS 'MODULE_PATHNAME' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;
CREATE FUNCTION "similarity_search"(varchar, varchar, float4 = 0.85, int = 1, aromaticity_mode = 'AUTO', tautomer_mode = 'IGNORE', int = -1, boolean = false) RETURNS TABLE (compound int, score float4) AS 'MODULE_PATHNAME' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;
CREATE FUNCTION "similarity"(varchar, varchar, int = 1, aromaticity_mode = 'AUTO') RETURNS float4 AS 'MODULE_PATHNAME' LANGUAGE C IMMUTABLE STRICT PARALLEL RESTRICTED;
CREATE FUNCTION "segments"(varchar) RETURNS TABLE (name varchar, molecules int, deletes int, size bigint) AS 'MODULE_PATHNAME' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;


-- sync_data(index, verbose, optimize, rebuild) brings an index up to date with its table by the audited changes of the
-- compounds. Asked to rebuild, it builds the index anew from all compounds of the table instead, in files of its own:
-- the version the index has answers the searches until the transaction of the rebuild commits (cleanup removes it
-- afterwards), and the index gets what only a new one does, like the fields as the current version of the extension
-- indexes them and the compounds an earlier version refused.
CREATE FUNCTION "sync_data"(varchar, boolean = false, boolean = true, boolean = false) RETURNS void AS 'MODULE_PATHNAME' LANGUAGE C VOLATILE STRICT SECURITY DEFINER SET search_path = pg_catalog, pg_temp;


-- cleanup(index) removes the files of the versions of an index other than its current one, and all files of an index
-- that has been removed. It locks the configuration of the index against synchronizations, which takes a privilege the
-- owner of the extension lacks unless a superuser, so it runs with the privileges of its owner, as sync_data does.
CREATE FUNCTION "cleanup"(varchar) RETURNS void AS 'MODULE_PATHNAME' LANGUAGE C VOLATILE STRICT SECURITY DEFINER SET search_path = pg_catalog, pg_temp;


-- The functions running with the privileges of their owner (SECURITY DEFINER), the generated functions of the audit
-- triggers included, fix their search_path, so that no caller substitutes its own functions and operators for those they
-- use, and quote every name they put into a statement.
-- Generates the function of the audit triggers of an index, anew for an index that has one. Every change of a compound
-- makes a new version of its audit row, also of a row that is pending already, so that a synchronization running
-- meanwhile, which removes only the versions it has read, leaves the change for the next one. A changed identifier of a
-- compound removes the document of the old one and adds that of the new one.
-- The function and the triggers of an index are no members of the extension, as pg_dump has to dump them, but depend on
-- it (DEPENDS ON EXTENSION), so that DROP EXTENSION drops them: they would fail every change of the table without the
-- tables of the extension.
CREATE FUNCTION "create_audit_function"(index_name varchar) RETURNS void AS $$
DECLARE
    idx int;
    table_ident text;
    id_ident text;
    molfile_ident text;
BEGIN
    SELECT tbl.id, format('%I.%I', tbl.schema_name, tbl.table_name), format('%I', tbl.id_column), format('%I', tbl.molfile_column)
        INTO idx, table_ident, id_ident, molfile_ident
        FROM sachem.configuration AS tbl WHERE tbl.index_name = "create_audit_function".index_name;

    IF NOT FOUND THEN
        RAISE EXCEPTION 'index "%" does not exist', index_name USING ERRCODE = 'undefined_object';
    END IF;

    EXECUTE format('CREATE OR REPLACE FUNCTION sachem.%I() RETURNS trigger AS %L LANGUAGE plpgsql SECURITY DEFINER SET search_path = pg_catalog, pg_temp',
        index_name || '_compound_audit', format($body$
BEGIN
    IF TG_OP = 'INSERT' THEN
        IF NEW.%2$s IS NOT NULL THEN
            INSERT INTO sachem.compound_audit AS audit (index, id, delete) VALUES (%1$s, NEW.%3$s, false)
                ON CONFLICT (index, id) DO UPDATE SET delete = audit.delete;
        END IF;

        RETURN NEW;
    ELSIF TG_OP = 'UPDATE' THEN
        IF OLD.%3$s IS DISTINCT FROM NEW.%3$s THEN
            IF OLD.%2$s IS NOT NULL THEN
                INSERT INTO sachem.compound_audit (index, id, delete) VALUES (%1$s, OLD.%3$s, true)
                    ON CONFLICT (index, id) DO UPDATE SET delete = true;
            END IF;

            IF NEW.%2$s IS NOT NULL THEN
                INSERT INTO sachem.compound_audit (index, id, delete) VALUES (%1$s, NEW.%3$s, true)
                    ON CONFLICT (index, id) DO UPDATE SET delete = true;
            END IF;
        ELSIF OLD.%2$s IS NULL AND NEW.%2$s IS NOT NULL THEN
            INSERT INTO sachem.compound_audit AS audit (index, id, delete) VALUES (%1$s, NEW.%3$s, false)
                ON CONFLICT (index, id) DO UPDATE SET delete = audit.delete;
        ELSIF OLD.%2$s IS NOT NULL AND NEW.%2$s IS NULL THEN
            INSERT INTO sachem.compound_audit (index, id, delete) VALUES (%1$s, NEW.%3$s, true)
                ON CONFLICT (index, id) DO UPDATE SET delete = true;
        ELSIF OLD.%2$s != NEW.%2$s THEN
            INSERT INTO sachem.compound_audit (index, id, delete) VALUES (%1$s, NEW.%3$s, true)
                ON CONFLICT (index, id) DO UPDATE SET delete = true;
        END IF;

        RETURN NEW;
    ELSIF TG_OP = 'DELETE' THEN
        IF OLD.%2$s IS NOT NULL THEN
            INSERT INTO sachem.compound_audit (index, id, delete) VALUES (%1$s, OLD.%3$s, true)
                ON CONFLICT (index, id) DO UPDATE SET delete = true;
        END IF;

        RETURN OLD;
    ELSIF TG_OP = 'TRUNCATE' THEN
        INSERT INTO sachem.compound_audit SELECT %1$s, %3$s, true FROM %4$s WHERE %2$s IS NOT NULL
            ON CONFLICT (index, id) DO UPDATE SET delete = true;

        RETURN NULL;
    END IF;
END
$body$, idx, molfile_ident, id_ident, table_ident));

    -- anew, as CREATE OR REPLACE FUNCTION drops it
    EXECUTE format('ALTER FUNCTION sachem.%I() DEPENDS ON EXTENSION sachem', index_name || '_compound_audit');
END
$$ LANGUAGE plpgsql STRICT SECURITY DEFINER SET search_path = pg_catalog, pg_temp;


CREATE FUNCTION "add_index"(index_name varchar, schema_name varchar, table_name varchar, id_column varchar = 'id', molfile_column varchar = 'molfile', threads int = 4, segments int = 4, buffered_docs int = 1000, buffer_size float8 = 64) RETURNS void AS $$
DECLARE
    idx int;
    table_ident text := format('%I.%I', schema_name, table_name);
    id_ident text := format('%I', id_column);
BEGIN
    -- the role calling the function, which is the current one outside it, has to have the privilege to read the table
    IF NOT has_table_privilege(coalesce(nullif(current_setting('role'), 'none'), session_user)::name, table_ident, 'SELECT') THEN
        RAISE EXCEPTION 'permission denied for table %', table_name USING ERRCODE = 'insufficient_privilege';
    END IF;

    INSERT INTO sachem.configuration (index_name, schema_name, table_name, id_column, molfile_column, threads, segments, buffered_docs, buffer_size, version)
        VALUES (index_name, schema_name, table_name, id_column, molfile_column, threads, segments, buffered_docs, buffer_size, 0)
        RETURNING id INTO idx;

    PERFORM sachem.create_audit_function(index_name);

    EXECUTE format('CREATE TRIGGER %I AFTER INSERT OR UPDATE OR DELETE ON %s FOR EACH ROW EXECUTE PROCEDURE sachem.%I()',
        index_name || '_sachem_compound_audit', table_ident, index_name || '_compound_audit');

    EXECUTE format('CREATE TRIGGER %I BEFORE TRUNCATE ON %s FOR EACH STATEMENT EXECUTE PROCEDURE sachem.%I()',
        index_name || '_sachem_truncate_compound_audit', table_ident, index_name || '_compound_audit');

    EXECUTE format('INSERT INTO sachem.compound_audit (index, id, delete) SELECT %s, %s, false FROM %s', idx, id_ident, table_ident);

    EXECUTE format('ALTER TRIGGER %I ON %s DEPENDS ON EXTENSION sachem', index_name || '_sachem_compound_audit', table_ident);
    EXECUTE format('ALTER TRIGGER %I ON %s DEPENDS ON EXTENSION sachem', index_name || '_sachem_truncate_compound_audit', table_ident);
END
$$ LANGUAGE plpgsql STRICT SECURITY DEFINER SET search_path = pg_catalog, pg_temp;


-- The audit triggers are found by their function, so that an index is removed also when its table was renamed, or
-- dropped together with the triggers.
CREATE FUNCTION "remove_index"(index_name varchar) RETURNS void AS $$
DECLARE
    idx int;
    audit_function regprocedure;
    audit_trigger record;
BEGIN
    SELECT id INTO idx FROM sachem.configuration AS tbl WHERE tbl.index_name = "remove_index".index_name;

    IF NOT FOUND THEN
        RAISE EXCEPTION 'index "%" does not exist', index_name USING ERRCODE = 'undefined_object';
    END IF;

    DELETE FROM sachem.compound_audit WHERE index = idx;
    DELETE FROM sachem.compound_errors WHERE index = idx;
    DELETE FROM sachem.configuration AS tbl WHERE tbl.id = idx;

    audit_function := to_regprocedure(format('sachem.%I()', index_name || '_compound_audit'));

    IF audit_function IS NOT NULL THEN
        FOR audit_trigger IN SELECT tgname, tgrelid::regclass AS relation FROM pg_trigger WHERE tgfoid = audit_function::oid
        LOOP
            EXECUTE format('DROP TRIGGER %I ON %s', audit_trigger.tgname, audit_trigger.relation);
        END LOOP;

        EXECUTE format('DROP FUNCTION %s', audit_function);
    END IF;

    PERFORM sachem.cleanup(index_name);
END
$$ LANGUAGE plpgsql STRICT SECURITY DEFINER SET search_path = pg_catalog, pg_temp;


-- Only the owner of the extension, the owner of the database and the roles granted these functions manage indexes, and
-- only those of the tables they may read: like the searches, add_index and sync_data require the privilege to read the
-- indexed table, because an index and the log of its errors tell what the table holds. The owner of the database
-- manages indexes whoever owns the extension, because a database restored from a dump has the extension created anew,
-- and so owned, by the role that restores it.
REVOKE EXECUTE ON FUNCTION "create_audit_function"(varchar) FROM PUBLIC;
REVOKE EXECUTE ON FUNCTION "add_index"(varchar, varchar, varchar, varchar, varchar, int, int, int, float8) FROM PUBLIC;
REVOKE EXECUTE ON FUNCTION "remove_index"(varchar) FROM PUBLIC;
REVOKE EXECUTE ON FUNCTION "sync_data"(varchar, boolean, boolean, boolean) FROM PUBLIC;
REVOKE EXECUTE ON FUNCTION "cleanup"(varchar) FROM PUBLIC;

GRANT EXECUTE ON FUNCTION "create_audit_function"(varchar) TO @extowner@, pg_database_owner;
GRANT EXECUTE ON FUNCTION "add_index"(varchar, varchar, varchar, varchar, varchar, int, int, int, float8) TO @extowner@, pg_database_owner;
GRANT EXECUTE ON FUNCTION "remove_index"(varchar) TO @extowner@, pg_database_owner;
GRANT EXECUTE ON FUNCTION "sync_data"(varchar, boolean, boolean, boolean) TO @extowner@, pg_database_owner;
GRANT EXECUTE ON FUNCTION "cleanup"(varchar) TO @extowner@, pg_database_owner;


-- The index access method "sachem" lets the database maintain and search an index of the molecules of a column like any
-- other index of its own, CREATE INDEX ... USING sachem (molfile). A query is a value of one of the types below, made
-- by the function of the same name, whose arguments default as those of the search functions do. The operators @> and
-- % select the rows whose molecules match a query, a substructure query and a similarity query respectively.
CREATE FUNCTION "index_handler"(internal) RETURNS index_am_handler AS 'MODULE_PATHNAME', 'sachem_index_handler' LANGUAGE C;
CREATE ACCESS METHOD sachem TYPE INDEX HANDLER "index_handler";

CREATE TYPE substructure_query AS (query varchar, search_mode search_mode, charge_mode charge_mode, isotope_mode isotope_mode, radical_mode radical_mode, stereo_mode stereo_mode, aromaticity_mode aromaticity_mode, tautomer_mode tautomer_mode, matching_limit bigint);
CREATE TYPE similarity_query AS (query varchar, threshold float4, radius int, aromaticity_mode aromaticity_mode, tautomer_mode tautomer_mode);

CREATE FUNCTION "substructure_query"(query varchar, search_mode search_mode = 'SUBSTRUCTURE', charge_mode charge_mode = 'DEFAULT_AS_ANY', isotope_mode isotope_mode = 'IGNORE', radical_mode radical_mode = 'IGNORE', stereo_mode stereo_mode = 'IGNORE', aromaticity_mode aromaticity_mode = 'AUTO', tautomer_mode tautomer_mode = 'IGNORE', matching_limit bigint = 0) RETURNS substructure_query AS $$
    SELECT ROW($1, $2, $3, $4, $5, $6, $7, $8, $9)::sachem.substructure_query
$$ LANGUAGE SQL IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION "similarity_query"(query varchar, threshold float4 = 0.85, radius int = 1, aromaticity_mode aromaticity_mode = 'AUTO', tautomer_mode tautomer_mode = 'IGNORE') RETURNS similarity_query AS $$
    SELECT ROW($1, $2, $3, $4, $5)::sachem.similarity_query
$$ LANGUAGE SQL IMMUTABLE STRICT PARALLEL SAFE;

-- The functions of the operators are declared expensive, as they are: a scan of an index does not call them, whereas a
-- call for a single row converts the molecule of the row as an index does, so no plan that would call one for every row
-- of a table should look better than a scan. They are PARALLEL RESTRICTED like the search functions, so a scan of an
-- index runs in the leader of a parallel query, where the JVM is.
CREATE FUNCTION "matches_substructure_query"(text, substructure_query) RETURNS boolean AS 'MODULE_PATHNAME', 'sachem_matches_substructure_query' LANGUAGE C IMMUTABLE STRICT PARALLEL RESTRICTED COST 10000;
CREATE FUNCTION "matches_similarity_query"(text, similarity_query) RETURNS boolean AS 'MODULE_PATHNAME', 'sachem_matches_similarity_query' LANGUAGE C IMMUTABLE STRICT PARALLEL RESTRICTED COST 10000;

-- The planner takes the selectivity of a substructure condition from the index of the column, when the query is known
-- as the condition is planned, and a small fraction otherwise. So it takes that of a similarity condition, which the
-- index estimates by comparing a sample of its molecules with the query.
CREATE FUNCTION "substructure_selectivity"(internal, oid, internal, integer) RETURNS float8 AS 'MODULE_PATHNAME', 'sachem_substructure_selectivity' LANGUAGE C STABLE STRICT;
CREATE FUNCTION "similarity_selectivity"(internal, oid, internal, integer) RETURNS float8 AS 'MODULE_PATHNAME', 'sachem_similarity_selectivity' LANGUAGE C STABLE STRICT;

CREATE OPERATOR @> (LEFTARG = text, RIGHTARG = substructure_query, FUNCTION = "matches_substructure_query", RESTRICT = "substructure_selectivity", JOIN = contjoinsel);
CREATE OPERATOR % (LEFTARG = text, RIGHTARG = similarity_query, FUNCTION = "matches_similarity_query", RESTRICT = "similarity_selectivity", JOIN = contjoinsel);

CREATE OPERATOR CLASS molfile_ops DEFAULT FOR TYPE text USING sachem AS
    OPERATOR 1 @> (text, substructure_query),
    OPERATOR 2 % (text, similarity_query);

-- The predicates has_substructure(molecule, query, ...) and is_similar(molecule, query, ...) say the same as the operators
-- do, with the arguments of the queries following the molecule. The planner takes a call on an indexed column for the
-- condition of the index (by the support function), so a query using them needs neither the operators, which are to be
-- written with their schema unless the search_path has it, nor the query types.
CREATE FUNCTION "query_support"(internal) RETURNS internal AS 'MODULE_PATHNAME', 'sachem_query_support' LANGUAGE C STRICT;

CREATE FUNCTION "has_substructure"(molecule text, query varchar, search_mode search_mode = 'SUBSTRUCTURE', charge_mode charge_mode = 'DEFAULT_AS_ANY', isotope_mode isotope_mode = 'IGNORE', radical_mode radical_mode = 'IGNORE', stereo_mode stereo_mode = 'IGNORE', aromaticity_mode aromaticity_mode = 'AUTO', tautomer_mode tautomer_mode = 'IGNORE', matching_limit bigint = 0) RETURNS boolean AS 'MODULE_PATHNAME', 'sachem_has_substructure' LANGUAGE C IMMUTABLE STRICT PARALLEL RESTRICTED COST 10000 SUPPORT "query_support";
CREATE FUNCTION "is_similar"(molecule text, query varchar, threshold float4 = 0.85, radius int = 1, aromaticity_mode aromaticity_mode = 'AUTO', tautomer_mode tautomer_mode = 'IGNORE') RETURNS boolean AS 'MODULE_PATHNAME', 'sachem_is_similar' LANGUAGE C IMMUTABLE STRICT PARALLEL RESTRICTED COST 10000 SUPPORT "query_support";

-- An index may include the column of the identifiers of its rows, CREATE INDEX ... USING sachem (molfile) INCLUDE (id).
-- The functions substructure_search, similarity_search, index_size and segments then take its name as well, written as
-- in a query (with a schema, or found by the search_path), unless an index of the configuration has that name: the
-- search functions return the identifiers of the rows that the query sees.
--
-- index_messages(index) lists what the indexer has said about the molecules of the rows of such an index: the warnings
-- about indexed molecules and the reasons why the others are left out, with the identifiers and the addresses of the
-- rows. Like the search functions, it requires the privilege to read the table.
CREATE FUNCTION "index_messages"(varchar) RETURNS TABLE (compound int, address tid, message varchar) AS 'MODULE_PATHNAME', 'sachem_index_messages' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;

-- The planner takes a thousand rows for every call of a search function. For substructure_search and similarity_search
-- over an index of the access method, the support function estimates the rows by the index, when the arguments of the
-- call are known as the query is planned.
CREATE FUNCTION "search_support"(internal) RETURNS internal AS 'MODULE_PATHNAME', 'sachem_search_support' LANGUAGE C STRICT;

ALTER FUNCTION "substructure_search"(varchar, varchar, search_mode, charge_mode, isotope_mode, radical_mode, stereo_mode, aromaticity_mode, tautomer_mode, int, boolean, bigint) SUPPORT "search_support";
ALTER FUNCTION "similarity_search"(varchar, varchar, float4, int, aromaticity_mode, tautomer_mode, int, boolean) SUPPORT "search_support";
