-- complain if script is sourced in psql, rather than via ALTER EXTENSION
\echo Use "ALTER EXTENSION sachem UPDATE TO '2.7'" to load this file. \quit


-- The checks of the threads, segments, buffered docs and buffer size of an index tested its molfile column instead. The
-- new checks have the names that a new installation gives them.
ALTER TABLE configuration
    DROP CONSTRAINT configuration_molfile_column_check1,
    DROP CONSTRAINT configuration_molfile_column_check2,
    DROP CONSTRAINT configuration_molfile_column_check3,
    DROP CONSTRAINT configuration_molfile_column_check4,
    ADD CONSTRAINT configuration_threads_check CHECK (threads > 0),
    ADD CONSTRAINT configuration_segments_check CHECK (segments > 0),
    ADD CONSTRAINT configuration_buffered_docs_check CHECK (buffered_docs >= 0),
    ADD CONSTRAINT configuration_buffer_size_check CHECK (buffer_size >= 0),
    ADD CONSTRAINT configuration_check CHECK (buffered_docs > 0 OR buffer_size > 0);


-- The log of errors quotes the compounds that an index refuses, so a role reads there only the errors of the indexes
-- whose tables it may read.
ALTER TABLE compound_errors ENABLE ROW LEVEL SECURITY;

CREATE POLICY compound_errors_readable ON compound_errors FOR SELECT USING (EXISTS (
    SELECT 1 FROM configuration AS tbl WHERE tbl.id = compound_errors.index
        AND has_table_privilege(to_regclass(format('%I.%I', tbl.schema_name, tbl.table_name)), 'SELECT')));


-- The configuration of the indexes is dumped with the database. Its sequence can be read by everyone, as pg_dump reads
-- it as the role that runs it.
SELECT pg_catalog.pg_extension_config_dump('configuration', '');
SELECT pg_catalog.pg_extension_config_dump('configuration_id_seq', '');

GRANT SELECT ON SEQUENCE configuration_id_seq TO PUBLIC;


-- The functions reading an index are STABLE and those changing it VOLATILE, and cleanup fixes its search_path and runs
-- with the privileges of its owner, which let it lock the configuration of the index. The functions that change nothing
-- are PARALLEL RESTRICTED, so that the queries calling them can use parallel workers for the rest of their work.
ALTER FUNCTION "index_size"(varchar) STABLE STRICT PARALLEL RESTRICTED;
ALTER FUNCTION "substructure_search"(varchar, varchar, search_mode, charge_mode, isotope_mode, radical_mode, stereo_mode, aromaticity_mode, tautomer_mode, int, boolean, bigint) STABLE PARALLEL RESTRICTED;
ALTER FUNCTION "similarity_search"(varchar, varchar, float4, int, aromaticity_mode, tautomer_mode, int, boolean) STABLE PARALLEL RESTRICTED;
ALTER FUNCTION "similarity"(varchar, varchar, int, aromaticity_mode) PARALLEL RESTRICTED;
ALTER FUNCTION "cleanup"(varchar) VOLATILE SECURITY DEFINER SET search_path = pg_catalog, pg_temp;
ALTER FUNCTION "segments"(varchar) STABLE PARALLEL RESTRICTED;


-- sync_data gets the argument that rebuilds an index. The function of the earlier arguments is dropped, as a call that
-- leaves the last arguments out would fit both.
DROP FUNCTION "sync_data"(varchar, boolean, boolean);
CREATE FUNCTION "sync_data"(varchar, boolean = false, boolean = true, boolean = false) RETURNS void AS 'MODULE_PATHNAME' LANGUAGE C VOLATILE STRICT SECURITY DEFINER SET search_path = pg_catalog, pg_temp;


-- The functions managing the indexes as sachem--2.7.sql defines them.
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


CREATE OR REPLACE FUNCTION "add_index"(index_name varchar, schema_name varchar, table_name varchar, id_column varchar = 'id', molfile_column varchar = 'molfile', threads int = 4, segments int = 4, buffered_docs int = 1000, buffer_size float8 = 64) RETURNS void AS $$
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


CREATE OR REPLACE FUNCTION "remove_index"(index_name varchar) RETURNS void AS $$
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


-- Only the owner of the extension, the owner of the database and the roles granted these functions manage indexes. The
-- owner of the extension is read from the catalog, as an update script is given the role that runs the update in its
-- place.
REVOKE EXECUTE ON FUNCTION "create_audit_function"(varchar) FROM PUBLIC;
REVOKE EXECUTE ON FUNCTION "add_index"(varchar, varchar, varchar, varchar, varchar, int, int, int, float8) FROM PUBLIC;
REVOKE EXECUTE ON FUNCTION "remove_index"(varchar) FROM PUBLIC;
REVOKE EXECUTE ON FUNCTION "sync_data"(varchar, boolean, boolean, boolean) FROM PUBLIC;
REVOKE EXECUTE ON FUNCTION "cleanup"(varchar) FROM PUBLIC;

DO $$
DECLARE
    owner name;
BEGIN
    SELECT pg_get_userbyid(extowner) INTO owner FROM pg_extension WHERE extname = 'sachem';

    EXECUTE format('GRANT EXECUTE ON FUNCTION "create_audit_function"(varchar) TO %I, pg_database_owner', owner);
    EXECUTE format('GRANT EXECUTE ON FUNCTION "add_index"(varchar, varchar, varchar, varchar, varchar, int, int, int, float8) TO %I, pg_database_owner', owner);
    EXECUTE format('GRANT EXECUTE ON FUNCTION "remove_index"(varchar) TO %I, pg_database_owner', owner);
    EXECUTE format('GRANT EXECUTE ON FUNCTION "sync_data"(varchar, boolean, boolean, boolean) TO %I, pg_database_owner', owner);
    EXECUTE format('GRANT EXECUTE ON FUNCTION "cleanup"(varchar) TO %I, pg_database_owner', owner);
END
$$;


-- The audit functions of the existing indexes are generated anew, and their triggers depend on the extension like those
-- of new indexes. An extension script may replace only the functions of its extension, so an audit function is a member
-- of the extension while it is replaced.
DO $$
DECLARE
    name varchar;
    audit_function text;
    audit_trigger record;
BEGIN
    FOR name IN SELECT index_name FROM configuration
    LOOP
        audit_function := format('sachem.%I()', name || '_compound_audit');

        IF to_regprocedure(audit_function) IS NOT NULL THEN
            EXECUTE format('ALTER EXTENSION sachem ADD FUNCTION %s', audit_function);
        END IF;

        PERFORM create_audit_function(name);

        EXECUTE format('ALTER EXTENSION sachem DROP FUNCTION %s', audit_function);

        FOR audit_trigger IN SELECT tgname, tgrelid::regclass AS relation FROM pg_trigger WHERE tgfoid = audit_function::regprocedure
        LOOP
            EXECUTE format('ALTER TRIGGER %I ON %s DEPENDS ON EXTENSION sachem', audit_trigger.tgname, audit_trigger.relation);
        END LOOP;
    END LOOP;
END
$$;
