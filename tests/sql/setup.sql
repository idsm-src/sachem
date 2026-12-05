--
-- The data of the tests: a sample of two thousand PubChem compounds, a table of SMILES queries, and an index of the
-- access method over the compounds.
--
-- the extension may be created in any schema: the tests find it in the schema sachem, to which it is moved if need be
do $$
begin
    if (select extnamespace::regnamespace::text from pg_extension where extname = 'sachem') <> 'sachem' then
        create schema if not exists sachem;
        alter extension sachem set schema sachem;
    end if;
end
$$;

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

select sachem.index_size('molecules_index') as index;
select count(*) as messages from sachem.index_messages('molecules_index');

vacuum analyze molecules;
analyze queries;
