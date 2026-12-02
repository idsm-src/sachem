--
-- Joins by the conditions of the access method: a scan is repeated for the rows of the other tables, and it skips the
-- table where the query uses nothing of the molecules but their identifiers.
--
set search_path = public, sachem;

-- the pairs that the search function finds for the queries, which the joins are compared with
create temporary table pairs as
    select q.id as query, r.compound from queries q, lateral substructure_search('molecules_index', q.smiles) r;
analyze pairs;

create function same(found varchar, queries int[]) returns boolean language sql as
$$
    select found = coalesce(string_agg(query || ':' || compound, ',' order by query, compound), '')
        from pairs where query = any(queries);
$$;

-- an inner join that uses the identifiers alone
explain (costs off) select q.id, m.id from queries q join molecules m on m.molfile @> substructure_query(q.smiles)
    where q.id < 5;
select count(*), same(string_agg(q.id || ':' || m.id, ',' order by q.id, m.id), '{0,1,2,3,4}')
    from queries q join molecules m on m.molfile @> substructure_query(q.smiles) where q.id < 5;

-- an outer join, also of queries that find nothing
explain (costs off) select q.id, m.id from queries q left join molecules m on m.molfile @> substructure_query(q.smiles)
    where q.id in (2, 8, 32);
select q.id, count(*), count(m.id), (select count(*) from pairs where query = q.id) as found
    from queries q left join molecules m on m.molfile @> substructure_query(q.smiles)
    where q.id in (2, 8, 32) group by q.id order by q.id;

-- a join whose output uses the molecules reads the table
explain (costs off) select q.id, length(m.molfile) from queries q join molecules m on m.molfile @> substructure_query(q.smiles)
    where q.id < 5;
select count(*), sum(length(m.molfile)) = (select sum(length(molfile)) from pairs join molecules on id = compound
        where query < 5) as same
    from queries q join molecules m on m.molfile @> substructure_query(q.smiles) where q.id < 5;

-- and so does one with another condition on the molecules, which the scan does not serve
explain (costs off) select q.id, m.id from queries q join molecules m on m.molfile @> substructure_query(q.smiles)
    and length(m.molfile) > 100 * length(q.smiles) where q.id < 5;
select count(*) = (select count(*) from pairs join molecules on id = compound join queries q on q.id = query
        where query < 5 and length(molfile) > 100 * length(q.smiles)) as same
    from queries q join molecules m on m.molfile @> substructure_query(q.smiles)
        and length(m.molfile) > 100 * length(q.smiles) where q.id < 5;

-- conditions joining the molecules with two tables
explain (costs off) select a.id, b.id, m.id from queries a, queries b, molecules m
    where m.molfile @> substructure_query(a.smiles) and m.molfile @> substructure_query(b.smiles) and a.id < b.id and b.id < 4;
select count(*), sum(m.id::bigint) = (select sum(x.compound::bigint) from pairs x join pairs y using (compound)
        where x.query < y.query and y.query < 4) as same
    from queries a, queries b, molecules m
    where m.molfile @> substructure_query(a.smiles) and m.molfile @> substructure_query(b.smiles) and a.id < b.id and b.id < 4;

-- a condition of a join with another condition of the scan
explain (costs off) select q.id, m.id from queries q join molecules m on m.molfile @> substructure_query(q.smiles)
    where q.id < 5 and m.molfile @> substructure_query('N');
select count(*), sum(m.id::bigint) = (select sum(compound::bigint) from pairs
        where query < 5 and compound in (select compound from substructure_search('molecules_index', 'N'))) as same
    from queries q join molecules m on m.molfile @> substructure_query(q.smiles)
    where q.id < 5 and m.molfile @> substructure_query('N');

-- queries that find something, and those that find nothing
explain (costs off) select q.id from queries q
    where exists (select from molecules m where m.molfile @> substructure_query(q.smiles));
select count(*), count(*) = (select count(distinct query) from pairs) as same from queries q
    where exists (select from molecules m where m.molfile @> substructure_query(q.smiles));
select q.id from queries q
    where not exists (select from molecules m where m.molfile @> substructure_query(q.smiles)) order by q.id;

-- a join by similarity
explain (costs off) select q.id, m.id from queries q join molecules m on m.molfile % similarity_query(q.smiles, 0.5)
    where q.id < 10;
select count(*), sum(m.id::bigint) = (select sum(r.compound::bigint) from queries q,
        lateral similarity_search('molecules_index', q.smiles, 0.5) r where q.id < 10) as same
    from queries q join molecules m on m.molfile % similarity_query(q.smiles, 0.5) where q.id < 10;

-- the molecules of a table as the queries of its own index
select count(*), count(*) filter (where a.id = b.id) as themselves
    from (select * from molecules order by length(molfile), id limit 50) a
        join molecules b on b.molfile @> substructure_query(a.molfile::varchar, 'EXACT');

-- rows that are locked are read from the table
explain (costs off) select m.id from queries q join molecules m on m.molfile @> substructure_query(q.smiles)
    where q.id < 5 for update of m;

-- the joins give the same without the scans that skip the table
set enable_indexonlyscan = off;
explain (costs off) select q.id, m.id from queries q join molecules m on m.molfile @> substructure_query(q.smiles)
    where q.id < 5;
select count(*), same(string_agg(q.id || ':' || m.id, ',' order by q.id, m.id), '{0,1,2,3,4}')
    from queries q join molecules m on m.molfile @> substructure_query(q.smiles) where q.id < 5;
reset enable_indexonlyscan;

drop function same;
drop table pairs;
