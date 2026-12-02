--
-- Similarity searches: the search functions over both kinds of indexes and the operator of the access method find
-- the same compounds with the same scores.
--
set search_path = public, sachem;

-- the compounds similar to the smallest molecules, for several thresholds and radii
select threshold, radius, count(*) as molecules, sum(hits) as hits, bool_and(found) as found,
        bool_and(config = index) as index, bool_and(config_compounds = operator_compounds) as operator,
        md5(string_agg(id || ':' || config, ',' order by id)) as result
    from (values (0.9::float4, 1), (0.7, 1), (0.5, 1), (0.5, 2), (0.5, 3), (0.2, 1)) as limits (threshold, radius),
        (select * from molecules order by length(molfile), id limit 60) m,
        lateral (select count(*) as hits, coalesce(bool_or(compound = m.id and score = 1), false) as found,
                string_agg(compound || '=' || round(score::numeric, 4), ' ' order by compound) as config,
                string_agg(compound::text, ' ' order by compound) as config_compounds
            from similarity_search('molecules_config', m.molfile, threshold, radius)) c,
        lateral (select string_agg(compound || '=' || round(score::numeric, 4), ' ' order by compound) as index
            from similarity_search('molecules_index', m.molfile, threshold, radius)) i,
        lateral (select string_agg(n.id::text, ' ' order by n.id) as operator_compounds
            from molecules n where n.molfile % similarity_query(m.molfile, threshold, radius)) o
    group by threshold, radius order by threshold desc, radius;

-- queries given as SMILES
select q.id, q.smiles, c.count, c.best, c = i as index, c.count = o.count as operator
    from queries q,
        lateral (select count(*), round(max(score)::numeric, 4) as best
            from similarity_search('molecules_config', q.smiles, 0.4)) c,
        lateral (select count(*), round(max(score)::numeric, 4) as best
            from similarity_search('molecules_index', q.smiles, 0.4)) i,
        lateral (select count(*) from molecules m where m.molfile % similarity_query(q.smiles, 0.4)) o
    where q.id < 50 and c.count > 0
    order by q.id;

-- the best compounds of a search: as many as asked for, with the best scores first
select q.id, count(*), bool_and(score <= coalesce(previous, score)) as ordered, round(max(score)::numeric, 4) as best,
        round(max(score)::numeric, 4) = (select round(max(score)::numeric, 4)
            from similarity_search('molecules_index', q.smiles, 0.1)) as same
    from queries q,
        lateral (select compound, score, lag(score) over () as previous
            from similarity_search('molecules_index', q.smiles, 0.1, 1, 'AUTO', 'IGNORE', 5, true)) r
    where q.id in (0, 2, 5, 8, 31, 35)
    group by q.id order by q.id;

-- the similarity of two molecules
select a, b, round(similarity(a, b)::numeric, 4) as radius1, round(similarity(a, b, 2)::numeric, 4) as radius2,
        round(similarity(a, b, 3)::numeric, 4) as radius3
    from (values ('CCO', 'CCO'), ('CCO', 'CCN'), ('CCO', 'OCC'), ('c1ccccc1', 'C1=CC=CC=C1'), ('c1ccccc1', 'c1ccncc1'),
            ('CC(=O)Oc1ccccc1C(O)=O', 'OC(=O)c1ccccc1O'), ('C', 'CCCCCCCC')) as pairs (a, b);

-- a threshold that no similarity reaches is refused
select count(*) from similarity_search('molecules_index', 'CCO', 1.5);
select count(*) from molecules where molfile % similarity_query('CCO', 1.5);
