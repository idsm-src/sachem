-- complain if script is sourced in psql, rather than via ALTER EXTENSION
\echo Use "ALTER EXTENSION sachem UPDATE TO '3.1'" to load this file. \quit


-- The version 3.1 searches the tautomers of the query of a substructure search at once, as one molecule that stands for
-- them all, which is a change of the library alone: the objects of the extension stay as they are.
