--
-- Scans of an index of the access method: how they are planned and what they do in the plans of the queries.
--
set search_path = public, sachem;

-- the plans of the conditions: the identifiers alone come from the index, other columns from the table
explain (costs off) select id from molecules where molfile @> substructure_query('c1ccccc1');
explain (costs off) select id from molecules where molfile % similarity_query('c1ccccc1', 0.3);
explain (costs off) select id, molfile from molecules where molfile @> substructure_query('c1ccccc1');
explain (costs off) select id from molecules where has_substructure(molfile, 'c1ccccc1');
explain (costs off) select id from molecules where is_similar(molfile, 'c1ccccc1', 0.3);
explain (costs off) select count(*) from molecules where has_substructure(molfile, 'c1ccccc1') and id > 100000;

-- the planner takes the numbers of the rows that the conditions find from the index: of a substructure condition by
-- the candidates of the query, some of which the index matches with it, of a similarity condition by a sample of the
-- molecules
create function estimated(query text) returns bigint language plpgsql as
$$
    declare
        plan json;
    begin
        execute 'explain (format json) ' || query into plan;
        return (plan -> 0 -> 'Plan' ->> 'Plan Rows')::bigint;
    end
$$;

select threshold, found, estimated between found / 2 - 10 and found * 2 + 10 as estimated_so,
        searched between found / 2 - 10 and found * 2 + 10 as searched_so
    from (select threshold,
            (select count(*) from molecules where molfile % similarity_query('c1ccccc1', threshold)) as found,
            estimated(format('select id from molecules where molfile %% similarity_query(''c1ccccc1'', %s)',
                    threshold)) as estimated,
            estimated(format('select * from similarity_search(''molecules_index'', ''c1ccccc1'', %s)',
                    threshold)) as searched
        from (values (0.5::float4), (0.3), (0.2), (0.1)) as thresholds (threshold)) as estimates;

-- a query that few of the molecules having its rarest feature match, like an anion among the acids
select query, mode, found, estimated between found / 2 and found * 2 + 1 as estimated_so
    from (select query, mode,
            (select count(*) from molecules where molfile @> substructure_query(query, mode)) as found,
            estimated(format('select id from molecules where molfile @> substructure_query(%L, %L)', query,
                    mode)) as estimated
        from (values ('c1ccccc1', 'SUBSTRUCTURE'::search_mode), ('CC(=O)Oc1ccccc1', 'SUBSTRUCTURE'),
                ('OC(=O)c1ccccc1O', 'SUBSTRUCTURE'), ('[O-]C(=O)C', 'SUBSTRUCTURE'), ('C[N+](C)(C)C', 'SUBSTRUCTURE'),
                ('[nH]', 'SMARTS'), ('[CX3](=O)[OX2H1]', 'SMARTS'), ('CCO', 'EXACT')) as queries (query, mode))
            as estimates;

drop function estimated;

-- the identifiers that an index-only scan returns are those of the rows
select count(*), sum(id::bigint) from molecules where molfile @> substructure_query('c1ccncc1');
select count(*), sum(id::bigint) from molecules where molfile @> substructure_query('c1ccncc1') and length(molfile) > 0;
select count(*), sum(compound::bigint) from substructure_search('molecules_index', 'c1ccncc1');

-- a prepared statement whose query is a parameter
set plan_cache_mode = force_generic_plan;
prepare search(varchar) as select count(*) from molecules where molfile @> substructure_query($1);
explain (costs off) execute search('c1ccccc1');
execute search('c1ccccc1');
execute search('c1ccncc1');
deallocate search;
reset plan_cache_mode;

-- two conditions of one scan
explain (costs off) select count(*) from molecules
    where molfile @> substructure_query('c1ccccc1') and molfile @> substructure_query('C(=O)O');
select count(*) from molecules where molfile @> substructure_query('c1ccccc1') and molfile @> substructure_query('C(=O)O');
select count(*) from (select compound from substructure_search('molecules_index', 'c1ccccc1')
    intersect select compound from substructure_search('molecules_index', 'C(=O)O')) compounds;
select count(*) from molecules
    where molfile @> substructure_query('c1ccccc1') and molfile % similarity_query('OC(=O)c1ccccc1', 0.4);
select count(*) from (select compound from substructure_search('molecules_index', 'c1ccccc1')
    intersect select compound from similarity_search('molecules_index', 'OC(=O)c1ccccc1', 0.4)) compounds;

-- a query that is null matches nothing
select count(*) from molecules where molfile @> null::substructure_query;
select count(*) from molecules where molfile % null::similarity_query;

-- a scan that is not read to its end
select count(*) from (select id from molecules where molfile @> substructure_query('c1ccccc1') limit 5) rows;
select exists (select from molecules where molfile @> substructure_query('c1ccccc1'));
select count(*) from (select id from molecules where molfile @> substructure_query('C') limit 1900) rows;

begin;
declare found cursor for select id from molecules where molfile @> substructure_query('CCO');
move 3 from found;
select count(*) from (select id from molecules where molfile @> substructure_query('CCO')) rows;
move all from found;
close found;
commit;

-- the operators without an index
set enable_indexscan = off;
set enable_indexonlyscan = off;
set enable_bitmapscan = off;
explain (costs off) select count(*) from molecules where molfile @> substructure_query('c1ccncc1') and id < 5000000;
select count(*) from molecules where molfile @> substructure_query('c1ccncc1') and id < 5000000;
select count(*) from molecules where molfile % similarity_query('c1ccncc1', 0.3) and id < 5000000;
reset enable_indexscan;
reset enable_indexonlyscan;
reset enable_bitmapscan;
select count(*) from molecules where molfile @> substructure_query('c1ccncc1') and id < 5000000;
select count(*) from molecules where molfile % similarity_query('c1ccncc1', 0.3) and id < 5000000;
select 'CCO'::text @> substructure_query('CO'), 'CCO'::text @> substructure_query('CN'), 'CCO'::text % similarity_query('CCO');

-- the rows that a query sees are decided by the table
begin;
select count(*) from molecules where molfile @> substructure_query('c1ccncc1');
delete from molecules where id in (select id from molecules where molfile @> substructure_query('c1ccncc1') order by id limit 7);
select count(*) from molecules where molfile @> substructure_query('c1ccncc1');
select count(*) from substructure_search('molecules_index', 'c1ccncc1');
rollback;
select count(*) from molecules where molfile @> substructure_query('c1ccncc1');

-- the options of an index
alter index molecules_index set (threads = 2);
select count(*) from molecules where molfile @> substructure_query('c1ccncc1');
alter index molecules_index reset (threads);
alter index molecules_index set (threads = 0);
alter index molecules_index set (buffered_docs = 0, buffer_size = 0);
create index wrong on molecules using sachem (molfile) with (nonsense = 1);
create index wrong on molecules using sachem (id);
create index wrong on molecules using sachem (molfile, molfile);
create index wrong on molecules using sachem (molfile) include (molfile);
create unique index wrong on molecules using sachem (molfile);

-- temporary and unlogged tables are not supported
create temporary table temporary_molecules (molfile text);
create index on temporary_molecules using sachem (molfile);
create unlogged table unlogged_molecules (molfile text);
create index on unlogged_molecules using sachem (molfile);
drop table unlogged_molecules;
