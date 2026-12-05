--
-- Changes of a table with an index of the access method: the index follows the rows that are added, changed and
-- removed, in transactions that commit and that are rolled back.
--
set search_path = public, sachem;

create table changed (id int primary key, molfile text);
create index changed_index on changed using sachem (molfile) include (id) with (segments = 2);

create function benzenes() returns table (rows bigint, compounds varchar) language sql as
$$
    select count(*), md5(coalesce(string_agg(id::text, ',' order by id), '')) from changed
        where molfile operator(sachem.@>) sachem.substructure_query('c1ccccc1');
$$;

-- a single row is found at once
insert into changed select id, molfile from molecules where id = (select min(id) from molecules);
select count(*) from changed where molfile @> substructure_query('C');

-- many rows in a transaction: found inside it, gone after its rollback
begin;
insert into changed select id, molfile from molecules where id % 4 = 0 on conflict do nothing;
select rows from benzenes();
rollback;
select rows from benzenes();

-- the same rows committed give what the index of all molecules gives for them
insert into changed select id, molfile from molecules where id % 4 = 0 on conflict do nothing;
select count(*) from changed;
select rows, compounds = (select md5(coalesce(string_agg(compound::text, ',' order by compound), ''))
        from substructure_search('molecules_index', 'c1ccccc1') where compound in (select id from changed)) as same
    from benzenes();
select count(*) as similar, count(*) = (select count(*) from similarity_search('molecules_index', 'OC(=O)c1ccccc1', 0.4)
        where compound in (select id from changed)) as same
    from changed where molfile % similarity_query('OC(=O)c1ccccc1', 0.4);
select index_size('changed_index');

-- changed and removed molecules
select count(*) from changed where molfile @> substructure_query('CCO', 'EXACT');
update changed set molfile = 'CCO'
    where id in (select id from changed where molfile @> substructure_query('c1ccccc1') order by id limit 10);
delete from changed where id in (select id from changed where molfile @> substructure_query('c1ccccc1') order by id limit 5);
select count(*) from changed where molfile @> substructure_query('CCO', 'EXACT');
select rows from benzenes();

-- a molecule that cannot be indexed, a null and a good one in one statement
insert into changed values (-1, 'this is no molecule'), (-2, null), (-3, 'c1ccccc1');
select id from changed where molfile @> substructure_query('c1ccccc1') and id < 0;
select compound, address is not null as address, left(split_part(message, E'\n', 1), 44) as message from index_messages('changed_index');

-- savepoints
begin;
savepoint first;
insert into changed values (-10, 'c1ccccc1O');
rollback to first;
insert into changed values (-11, 'c1ccccc1N');
savepoint second;
insert into changed values (-12, 'c1ccccc1S');
release second;
commit;
select id from changed where molfile @> substructure_query('c1ccccc1') and id < 0 order by id;

-- a row that a statement adds and takes back
insert into changed values (-12, 'c1ccccc1Cl') on conflict (id) do nothing;
insert into changed values (-12, 'c1ccccc1Cl') on conflict (id) do update set molfile = excluded.molfile;
select id from changed where molfile @> substructure_query('c1ccccc1Cl') and id < 0 order by id;
select id from changed where molfile @> substructure_query('c1ccccc1S') and id < 0 order by id;

-- a search in the transaction that has added the rows
begin;
insert into changed values (-20, 'c1ccccc1F'), (-21, 'c1ccccc1Br');
select id from changed where molfile @> substructure_query('c1ccccc1') and id < -15 order by id;
insert into changed values (-22, 'c1ccccc1I');
select id from changed where molfile @> substructure_query('c1ccccc1') and id < -15 order by id;
select compound from substructure_search('changed_index', 'c1ccccc1I') order by compound;
commit;
select id from changed where molfile @> substructure_query('c1ccccc1') and id < -15 order by id;

-- a row trigger that searches the index while its statement adds rows
create function count_pyridines() returns trigger language plpgsql as
$$
begin
    raise notice 'row %: % rows with a pyridine ring so far', new.id, (select count(*) from public.changed
        where molfile operator(sachem.@>) sachem.substructure_query('c1ccncc1') and id < -30);
    return new;
end
$$;
create trigger count_pyridines before insert on changed for each row when (new.id < -30) execute function count_pyridines();
insert into changed values (-31, 'c1ccncc1'), (-32, 'c1ccncc1C'), (-33, 'c1ccncc1N');
drop trigger count_pyridines on changed;
drop function count_pyridines;
select count(*) from changed where molfile @> substructure_query('c1ccncc1') and id < -30;

-- a statement that fails after it has added rows
insert into changed values (-40, 'c1ccccc1P'), (-3, 'a duplicate key');
select count(*) from changed where molfile @> substructure_query('c1ccccc1P');

-- vacuums remove the documents of the rows that the table has got rid of
select index_size('changed_index') > (select count(*) from changed where molfile is not null) as more;
vacuum (index_cleanup on) changed;
select index_size('changed_index') = (select count(*) from changed where molfile is not null) as same;

-- a vacuum whose other indexes are vacuumed by parallel workers vacuums the index in a parallel operation, where
-- it cannot take the transaction identifier by which the pages it gives back are used again: it takes one as it commits
create index changed_successor on changed ((id + 1));
delete from changed where molfile = 'CCO';
set min_parallel_index_scan_size = 0;
set max_parallel_maintenance_workers = 2;
select pg_snapshot_xmax(pg_current_snapshot())::text::bigint as xmax \gset
vacuum (parallel 2, index_cleanup on) changed;
select pg_snapshot_xmax(pg_current_snapshot())::text::bigint > :xmax as identifier;
reset max_parallel_maintenance_workers;
reset min_parallel_index_scan_size;
drop index changed_successor;
select index_size('changed_index') = (select count(*) from changed where molfile is not null) as same;

-- an index built anew finds what it has found before
create temporary table before as select * from benzenes();
reindex index changed_index;
select b.rows, b = a as same from before b, benzenes() a;
select compound, left(split_part(message, E'\n', 1), 44) as message from index_messages('changed_index');

-- the files of an index are in the pages of its relation
select pg_relation_size('changed_index') > current_setting('block_size')::int as files;

-- a table emptied in a transaction that is rolled back, and for good
begin;
truncate changed;
select rows from benzenes();
insert into changed values (-50, 'c1ccccc1');
select rows from benzenes();
rollback;
select b.rows, b = a as same from before b, benzenes() a;
truncate changed;
select rows from benzenes();
select index_size('changed_index');

-- molecules that are indexed with a warning, and the messages while an index is built
insert into changed values (1, 'c1ccccc1'), (2, 'xyz'), (3, repeat('*C*.', 130) || 'CCC'), (4, 'C1CC');
select compound, left(split_part(message, E'\n', 1), 71) as message from index_messages('changed_index') order by compound;
drop index changed_index;
create index changed_index on changed using sachem (molfile) include (id);
select compound, left(split_part(message, E'\n', 1), 71) as message from index_messages('changed_index') order by compound;
select id from changed where molfile @> substructure_query('CCC') order by id;

drop function benzenes;
drop table changed;
