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
