--
-- Substructure searches: the search functions over both kinds of indexes and the operator of the access method find
-- the same compounds.
--
set search_path = public, sachem;

-- the compounds of every query, by the function over the index of the configuration, with whether the function over
-- the index of the access method and the operator found the same
select q.id, q.smiles, f.count, left(f.compounds, 8) as compounds, f = i as index, f = o as operator
    from queries q,
        lateral (select count(*), md5(coalesce(string_agg(compound::text, ',' order by compound), '')) as compounds
            from substructure_search('molecules_config', q.smiles)) f,
        lateral (select count(*), md5(coalesce(string_agg(compound::text, ',' order by compound), '')) as compounds
            from substructure_search('molecules_index', q.smiles)) i,
        lateral (select count(*), md5(coalesce(string_agg(m.id::text, ',' order by m.id), '')) as compounds
            from molecules m where m.molfile @> substructure_query(q.smiles)) o
    order by q.id;

-- the smallest molecules, given as molfiles and searched exactly: each of them finds itself
select count(*) as molecules, count(*) filter (where found) as found, sum(hits) as hits,
        md5(string_agg(id || ':' || compounds, ',' order by id)) as compounds
    from (select * from molecules order by length(molfile), id limit 100) m,
        lateral (select count(*) as hits, coalesce(bool_or(compound = m.id), false) as found,
                string_agg(compound::text, ' ' order by compound) as compounds
            from substructure_search('molecules_index', m.molfile, 'EXACT')) r;

-- and so by the operator, as substructures
select count(*) as molecules, sum(hits) as hits, md5(string_agg(id || ':' || compounds, ',' order by id)) as compounds
    from (select * from molecules order by length(molfile), id limit 100) m,
        lateral (select count(*) as hits, string_agg(n.id::text, ' ' order by n.id) as compounds
            from molecules n where n.molfile @> substructure_query(m.molfile)) r;

-- the modes of the searches, over both indexes and by the operator
select mode, sum(config) as hits, bool_and(config_compounds = index_compounds) as index,
        bool_and(config_compounds = operator_compounds) as operator,
        md5(string_agg(id || ':' || config_compounds, ',' order by id)) as compounds
    from (values ('defaults', 'SUBSTRUCTURE', 'DEFAULT_AS_ANY', 'IGNORE', 'IGNORE', 'IGNORE', 'IGNORE'),
                ('exact', 'EXACT', 'DEFAULT_AS_ANY', 'IGNORE', 'IGNORE', 'IGNORE', 'IGNORE'),
                ('charges', 'SUBSTRUCTURE', 'DEFAULT_AS_UNCHARGED', 'IGNORE', 'IGNORE', 'IGNORE', 'IGNORE'),
                ('isotopes', 'SUBSTRUCTURE', 'DEFAULT_AS_ANY', 'DEFAULT_AS_STANDARD', 'IGNORE', 'IGNORE', 'IGNORE'),
                ('radicals', 'SUBSTRUCTURE', 'DEFAULT_AS_ANY', 'IGNORE', 'DEFAULT_AS_STANDARD', 'IGNORE', 'IGNORE'),
                ('stereo', 'SUBSTRUCTURE', 'DEFAULT_AS_ANY', 'IGNORE', 'IGNORE', 'STRICT', 'IGNORE'),
                ('tautomers', 'SUBSTRUCTURE', 'DEFAULT_AS_ANY', 'IGNORE', 'IGNORE', 'IGNORE', 'INCHI'),
                ('all', 'SUBSTRUCTURE', 'DEFAULT_AS_UNCHARGED', 'DEFAULT_AS_STANDARD', 'DEFAULT_AS_STANDARD', 'STRICT',
                    'INCHI'))
            as modes (mode, search, charge, isotope, radical, stereo, tautomer),
        (select * from queries where id < 50
            union all values (100, 'C[C@H](N)C(=O)O'), (101, 'C[C@@H](N)C(=O)O'), (102, 'C/C=C/C'), (103, 'C/C=C\C'),
                (104, 'CC(=O)[O-]'), (105, 'C[N+](C)(C)C'), (106, '[2H]C'), (107, 'O=C1C=CC=CN1'), (108, 'OC1=CC=CC=N1')) q,
        lateral (select count(*) as config, coalesce(string_agg(compound::text, ' ' order by compound), '') as config_compounds
            from substructure_search('molecules_config', q.smiles, search::search_mode, charge::charge_mode,
                isotope::isotope_mode, radical::radical_mode, stereo::stereo_mode, 'AUTO', tautomer::tautomer_mode)) c,
        lateral (select coalesce(string_agg(compound::text, ' ' order by compound), '') as index_compounds
            from substructure_search('molecules_index', q.smiles, search::search_mode, charge::charge_mode,
                isotope::isotope_mode, radical::radical_mode, stereo::stereo_mode, 'AUTO', tautomer::tautomer_mode)) i,
        lateral (select coalesce(string_agg(m.id::text, ' ' order by m.id), '') as operator_compounds
            from molecules m where m.molfile @> substructure_query(q.smiles, search::search_mode, charge::charge_mode,
                isotope::isotope_mode, radical::radical_mode, stereo::stereo_mode, 'AUTO', tautomer::tautomer_mode)) o
    group by mode order by mode;

-- the best compounds of a search: as many as asked for, with the best scores first
select q.id, count(*), min(score) <= max(score) as scored,
        bool_and(score <= coalesce(previous, score)) as ordered,
        bool_and(compound in (select compound from substructure_search('molecules_index', q.smiles))) as found
    from queries q,
        lateral (select compound, score, lag(score) over () as previous
            from substructure_search('molecules_index', q.smiles, 'SUBSTRUCTURE', 'DEFAULT_AS_ANY', 'IGNORE', 'IGNORE',
                'IGNORE', 'AUTO', 'IGNORE', 10, true)) r
    where q.id < 10
    group by q.id order by q.id;

-- a query that is no molecule
\set VERBOSITY sqlstate
select count(*) from substructure_search('molecules_index', 'this is no molecule');
select count(*) from molecules where molfile @> substructure_query('this is no molecule');
\set VERBOSITY default

-- an index that does not exist
select count(*) from substructure_search('nothing', 'C');
