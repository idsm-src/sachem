-- complain if script is sourced in psql, rather than via CREATE EXTENSION
\echo Use "CREATE EXTENSION sachem" to load this file. \quit


CREATE TYPE search_mode AS ENUM ('SUBSTRUCTURE', 'EXACT', 'SMARTS');
CREATE TYPE charge_mode AS ENUM ('IGNORE', 'DEFAULT_AS_UNCHARGED', 'DEFAULT_AS_ANY');
CREATE TYPE isotope_mode AS ENUM ('IGNORE', 'DEFAULT_AS_STANDARD', 'DEFAULT_AS_ANY');
CREATE TYPE radical_mode AS ENUM ('IGNORE', 'DEFAULT_AS_STANDARD', 'DEFAULT_AS_ANY');
CREATE TYPE stereo_mode AS ENUM ('IGNORE', 'STRICT');
CREATE TYPE aromaticity_mode AS ENUM ('PRESERVE', 'DETECT', 'AUTO');
CREATE TYPE tautomer_mode AS ENUM ('IGNORE', 'INCHI', 'INCHI_ALL_HYDROGENS');


-- The functions reading an index are STABLE: an IMMUTABLE function of constant arguments would be evaluated by the
-- planner, so that a plan cached by PL/pgSQL kept its result. They are PARALLEL RESTRICTED: the JVM of the backend
-- serves them, so they run in the leader of a parallel query, whereas a function left PARALLEL UNSAFE keeps every query
-- calling it from using parallel workers at all.
CREATE FUNCTION "index_size"(varchar) RETURNS int AS 'MODULE_PATHNAME' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;
CREATE FUNCTION "substructure_search"(varchar, varchar, search_mode = 'SUBSTRUCTURE', charge_mode = 'DEFAULT_AS_ANY', isotope_mode = 'IGNORE', radical_mode = 'IGNORE', stereo_mode = 'IGNORE', aromaticity_mode = 'AUTO', tautomer_mode = 'IGNORE', int = -1, boolean = false, bigint = 0) RETURNS TABLE (compound int, score float4) AS 'MODULE_PATHNAME' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;
CREATE FUNCTION "similarity_search"(varchar, varchar, float4 = 0.85, int = 1, aromaticity_mode = 'AUTO', tautomer_mode = 'IGNORE', int = -1, boolean = false) RETURNS TABLE (compound int, score float4) AS 'MODULE_PATHNAME' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;
CREATE FUNCTION "similarity"(varchar, varchar, int = 1, aromaticity_mode = 'AUTO') RETURNS float4 AS 'MODULE_PATHNAME' LANGUAGE C IMMUTABLE STRICT PARALLEL RESTRICTED;
CREATE FUNCTION "segments"(varchar) RETURNS TABLE (name varchar, molecules int, deletes int, size bigint) AS 'MODULE_PATHNAME' LANGUAGE C STABLE STRICT PARALLEL RESTRICTED;


-- The index access method "sachem" lets the database maintain and search an index of the molecules of a column like any
-- other index of its own, CREATE INDEX ... USING sachem (molfile). A query is a value of one of the types below, made
-- by the function of the same name, whose arguments default as those of the search functions do. The operators @> and
-- % select the rows whose molecules match a query, a substructure query and a similarity query respectively.
CREATE FUNCTION "index_handler"(internal) RETURNS index_am_handler AS 'MODULE_PATHNAME', 'sachem_index_handler' LANGUAGE C;
CREATE ACCESS METHOD sachem TYPE INDEX HANDLER "index_handler";

CREATE TYPE substructure_query AS (query varchar, search_mode search_mode, charge_mode charge_mode, isotope_mode isotope_mode, radical_mode radical_mode, stereo_mode stereo_mode, aromaticity_mode aromaticity_mode, tautomer_mode tautomer_mode, matching_limit bigint);
CREATE TYPE similarity_query AS (query varchar, threshold float4, radius int, aromaticity_mode aromaticity_mode, tautomer_mode tautomer_mode);

-- The constructors of the queries name no type, as the objects of the extension are found in no schema of their own:
-- the extension may be created in any schema and moved to another one (relocatable).
CREATE FUNCTION "substructure_query"(query varchar, search_mode search_mode = 'SUBSTRUCTURE', charge_mode charge_mode = 'DEFAULT_AS_ANY', isotope_mode isotope_mode = 'IGNORE', radical_mode radical_mode = 'IGNORE', stereo_mode stereo_mode = 'IGNORE', aromaticity_mode aromaticity_mode = 'AUTO', tautomer_mode tautomer_mode = 'IGNORE', matching_limit bigint = 0) RETURNS substructure_query AS $$
    SELECT $1, $2, $3, $4, $5, $6, $7, $8, $9
$$ LANGUAGE SQL IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION "similarity_query"(query varchar, threshold float4 = 0.85, radius int = 1, aromaticity_mode aromaticity_mode = 'AUTO', tautomer_mode tautomer_mode = 'IGNORE') RETURNS similarity_query AS $$
    SELECT $1, $2, $3, $4, $5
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

-- The functions substructure_search, similarity_search, index_size and segments take the name of an index, written as
-- in a query (with a schema, or found by the search_path). The search functions return the identifiers of the rows
-- that the query sees, which needs an index that includes the column of the identifiers of its rows, CREATE INDEX ...
-- USING sachem (molfile) INCLUDE (id).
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
