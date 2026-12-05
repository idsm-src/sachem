--
-- The extension may be created in any schema and moved to another one, as it relies neither on its schema nor on the
-- search_path: the searches, the changes and the maintenance of an index work in another schema, which the search_path
-- does not name.
--
create schema elsewhere;
alter extension sachem set schema elsewhere;
select extnamespace::regnamespace as schema from pg_extension where extname = 'sachem';
set search_path = public;
set enable_seqscan = off;

-- the searches by the operators, the predicates and the search functions
select count(*) as benzenes from molecules where molfile operator(elsewhere.@>) elsewhere.substructure_query('c1ccccc1');
select count(*) as benzenes from molecules where elsewhere.has_substructure(molfile, 'c1ccccc1');
select count(*) as benzenes from elsewhere.substructure_search('molecules_index', 'c1ccccc1');
select count(*) as exact from molecules where molfile operator(elsewhere.@>) elsewhere.substructure_query('c1ccccc1', 'EXACT');
select count(*) as similar from molecules
    where molfile operator(elsewhere.%) elsewhere.similarity_query('OC(=O)c1ccccc1', 0.5);
select count(*) as similar from molecules where elsewhere.is_similar(molfile, 'OC(=O)c1ccccc1', 0.5);
select count(*) as similar from elsewhere.similarity_search('molecules_index', 'OC(=O)c1ccccc1', 0.5);
select round(elsewhere.similarity('c1ccccc1', 'c1ccccc1O')::numeric, 4) as similarity;
select elsewhere.index_size('molecules_index') = (select count(*) from molecules) as documents;
select count(*) > 0 as segments from elsewhere.segments('molecules_index');
select count(*) as messages from elsewhere.index_messages('molecules_index');

-- an index built, changed, vacuumed and built anew in the other schema finds what the first one finds for its rows
create table moved (id int primary key, molfile text);
insert into moved select id, molfile from molecules where id % 3 = 0;
create index moved_index on moved using sachem (molfile) include (id);
insert into moved select id, molfile from molecules where id % 3 = 1;
delete from moved where id % 5 = 0;
vacuum (index_cleanup on) moved;
select elsewhere.index_size('moved_index') = (select count(*) from moved) as documents,
    (select string_agg(id::text, ',' order by id) from moved where molfile operator(elsewhere.@>) elsewhere.substructure_query('c1ccncc1')) =
    (select string_agg(compound::text, ',' order by compound) from elsewhere.substructure_search('molecules_index', 'c1ccncc1')
        where compound % 3 <> 2 and compound % 5 <> 0) as same;
reindex index moved_index;
select (select string_agg(id::text, ',' order by id) from moved where molfile operator(elsewhere.@>) elsewhere.substructure_query('c1ccncc1')) =
    (select string_agg(compound::text, ',' order by compound) from elsewhere.substructure_search('molecules_index', 'c1ccncc1')
        where compound % 3 <> 2 and compound % 5 <> 0) as same;
drop table moved;

-- and back
reset enable_seqscan;
reset search_path;
alter extension sachem set schema sachem;
drop schema elsewhere;
select extnamespace::regnamespace as schema from pg_extension where extname = 'sachem';
select count(*) as benzenes from molecules where molfile operator(sachem.@>) sachem.substructure_query('c1ccccc1');
