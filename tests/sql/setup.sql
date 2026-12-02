--
-- The data of the tests: a sample of two thousand PubChem compounds, a table of SMILES queries, and the two kinds of
-- indexes over the compounds.
--
\getenv abs_srcdir PG_ABS_SRCDIR
\set molecules :abs_srcdir '/data/molecules.tsv.gz'
\set queries :abs_srcdir '/data/queries.tsv'

create table molecules (id int primary key, molfile text not null);
create table queries (id int primary key, smiles varchar not null);

\set command '\\copy molecules from program ''gzip -dc "' :molecules '"'''
:command
\set command '\\copy queries from ''' :queries ''''
:command

select count(*) from molecules;
select count(*) from queries;

-- an index of the access method, which keeps the identifiers of the compounds for the search functions
create index molecules_index on molecules using sachem (molfile) include (id) with (segments = 2);

-- an index of the configuration, which is synchronized on demand
select sachem.add_index('molecules_config', 'public', 'molecules', 'id', 'molfile', 2, 2, 250, 0);
select sachem.sync_data('molecules_config');

select sachem.index_size('molecules_index') as index, sachem.index_size('molecules_config') as config;
select count(*) as errors from sachem.compound_errors;
select count(*) as messages from sachem.index_messages('molecules_index');

vacuum analyze molecules;
analyze queries;
