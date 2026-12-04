-- complain if script is sourced in psql, rather than via ALTER EXTENSION
\echo Use "ALTER EXTENSION sachem UPDATE TO '3.2'" to load this file. \quit


-- The version 3.2 takes a query that is a SMARTS pattern: a substructure search whose search mode says so matches the
-- pattern with the molecules, the other modes of the query not applying to it.
ALTER TYPE search_mode ADD VALUE 'SMARTS';
