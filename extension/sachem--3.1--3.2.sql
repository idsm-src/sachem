-- complain if script is sourced in psql, rather than via ALTER EXTENSION
\echo Use "ALTER EXTENSION sachem UPDATE TO '3.2'" to load this file. \quit


-- The version 3.2 takes a query that is a SMARTS pattern: a substructure search whose search mode says so matches the
-- pattern with the molecules. The other modes of the query do not apply to it, but the stereo mode: the stereo of the
-- pattern is looked at in a strict search only.
--
-- An index written by this version keeps the kinds of the atoms of its molecules, by which a search for a pattern
-- selects its candidates, and marks of the molecules: how many atoms and bonds with a configuration a molecule has,
-- by which a strict search for a pattern with stereo selects them too, and whether it has query bonds itself, which
-- lets a query with query bonds select its candidates by what such bonds stand for. An index built by an older
-- version is searched without them and stays as it is, also when it gets new molecules; it has them once it is built
-- anew (REINDEX).
ALTER TYPE search_mode ADD VALUE 'SMARTS';


-- A search with tautomers takes a hydrogen that the query has written as an atom for one that stays on its atom. The
-- tautomer mode INCHI_ALL_HYDROGENS lets such hydrogens of the heteroatoms of the tautomeric groups move as the others
-- do, between the heteroatoms of their group: the heteroatoms of a group then have to have, in the tautomer that is
-- found, as many hydrogens as the query has written for them. A hydrogen written on a carbon atom stays on its atom,
-- as the carbon atoms of the groups (of the keto-enol tautomerism) have hydrogens of their own in every tautomer.
ALTER TYPE tautomer_mode ADD VALUE 'INCHI_ALL_HYDROGENS';


-- The planner takes the selectivity of a similarity condition, and the number of the rows of a similarity search over
-- an index of the access method, from the index, which estimates them by comparing a sample of its molecules with
-- the query, when the query is known as it is planned.
CREATE FUNCTION "similarity_selectivity"(internal, oid, internal, integer) RETURNS float8 AS 'MODULE_PATHNAME', 'sachem_similarity_selectivity' LANGUAGE C STABLE STRICT;

ALTER OPERATOR % (text, similarity_query) SET (RESTRICT = "similarity_selectivity");
ALTER FUNCTION "similarity_search"(varchar, varchar, float4, int, aromaticity_mode, tautomer_mode, int, boolean) SUPPORT "search_support";
