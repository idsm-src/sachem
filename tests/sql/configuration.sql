--
-- Indexes of the configuration: they are told about the changes of their tables by triggers and follow them when
-- they are synchronized.
--
set search_path = public, sachem;
set client_min_messages = warning;

create schema data;
create table data.mols (id int primary key, molfile varchar);
insert into data.mols values (1, 'CCO'), (2, 'c1ccccc1'), (3, 'CC(=O)O'), (4, null);

create function compounds(index varchar, query varchar, mode search_mode = 'SUBSTRUCTURE') returns varchar language sql as
$$
    select coalesce(string_agg(compound::text, ',' order by compound), '-') from sachem.substructure_search(index, query, mode);
$$;

-- the first build
select add_index('first', 'data', 'mols', 'id', 'molfile', 2, 2, 10, 0);
select index_name, schema_name, table_name, id_column, molfile_column, threads, segments, buffered_docs, buffer_size
    from configuration where index_name = 'first';
select compounds('first', 'C');
select sync_data('first', false, true);
select compounds('first', 'C');

-- changes of the compounds are found after the next synchronization
insert into data.mols values (5, 'c1ccccc1O'), (6, 'CCN');
update data.mols set molfile = 'CCCC' where id = 2;
update data.mols set id = 30 where id = 3;
delete from data.mols where id = 1;
select compounds('first', 'C');
select cleanup('first');
select sync_data('first', false, true);
select compounds('first', 'c1ccccc1') as benzenes, compounds('first', 'C') as all, compounds('first', 'CCCC', 'EXACT') as butane;
select index_size('first');

-- a compound that cannot be indexed is left out and noted
insert into data.mols values (7, 'this is no molecule'), (8, 'OCCO');
select sync_data('first');
select compounds('first', 'O');
select compound, left(split_part(message, E'\n', 1), 44) as message from compound_errors
    where index = (select id from configuration where index_name = 'first') order by compound;
delete from data.mols where id = 7;

-- the index built anew
select sync_data('first', false, true, true);
select cleanup('first');
select compounds('first', 'C'), (select version from configuration where index_name = 'first') as version;
select count(*) as segments, sum(molecules) as molecules, sum(deletes) as deletes from segments('first');

-- names that have to be quoted
create schema "Weird Schema";
create table "Weird Schema"."My Table" ("The Id" int primary key, "Mol File" text);
insert into "Weird Schema"."My Table" values (12, 'c1ccncc1C'), (13, 'CCCl');
select add_index('Second_1', 'Weird Schema', 'My Table', 'The Id', 'Mol File');
select sync_data('Second_1');
select compounds('Second_1', 'c1ccncc1') as pyridines, compounds('Second_1', 'C') as all;
truncate "Weird Schema"."My Table";
select sync_data('Second_1');
select compounds('Second_1', 'C');

-- what an index cannot be made for
\set VERBOSITY terse
select add_index('first', 'data', 'mols');
select add_index('a name', 'data', 'mols');
select add_index('third', 'data', 'nothing');
select sync_data('nothing');
select remove_index('nothing');

-- an index of a column that the table does not have fails when it is synchronized
select add_index('third', 'data', 'mols', 'id', 'nothing');
select sync_data('third');
select remove_index('third');
\set VERBOSITY default

-- the removal of the indexes, also of an index whose table is gone
select remove_index('Second_1');
drop table data.mols;
select compounds('first', 'C');
select remove_index('first');
select index_name from configuration order by id;
select compounds('first', 'C');

drop function compounds;
drop table "Weird Schema"."My Table";
drop schema "Weird Schema";
drop schema data;
