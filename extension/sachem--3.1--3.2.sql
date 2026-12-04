-- complain if script is sourced in psql, rather than via ALTER EXTENSION
\echo Use "ALTER EXTENSION sachem UPDATE TO '3.2'" to load this file. \quit


-- The version 3.2 takes a query that is a SMARTS pattern: a substructure search whose search mode says so matches the
-- pattern with the molecules. The other modes of the query do not apply to it, but the stereo mode: the stereo of the
-- pattern is looked at in a strict search only.
--
-- An index written by this version keeps the kinds of the atoms of its molecules, by which a search for a pattern
-- selects its candidates. An index built by an older version is searched without them and stays as it is, also when it
-- gets new molecules; it has them once it is built anew (REINDEX).
ALTER TYPE search_mode ADD VALUE 'SMARTS';
