--
-- What the modes of a substructure search mean, on a few molecules made for it.
--
set search_path = public, sachem;

create table special (id int primary key, name varchar not null, molecule text not null);

insert into special values
    (1, 'acetic acid', 'CC(=O)O'),
    (2, 'acetate', 'CC(=O)[O-]'),
    (3, 'acetic acid with carbon 13', '[13CH3]C(=O)O'),
    (4, 'L-alanine', 'C[C@H](N)C(=O)O'),
    (5, 'D-alanine', 'C[C@@H](N)C(=O)O'),
    (6, 'alanine', 'CC(N)C(=O)O'),
    (7, 'methyl radical', '[CH3] |^1:0|'),
    (8, 'methane', 'C'),
    (9, '(E)-but-2-ene', 'C/C=C/C'),
    (10, '(Z)-but-2-ene', 'C/C=C\C'),
    (11, 'but-2-ene', 'CC=CC'),
    (12, 'benzene, aromatic', 'c1ccccc1'),
    (13, 'benzene, alternating', 'C1=CC=CC=C1'),
    (14, 'pyridin-2-one', 'O=C1C=CC=CN1'),
    (15, 'pyridin-2-ol', 'Oc1ccccn1'),
    (16, 'methanol with deuterium', '[2H]C([2H])([2H])O'),
    (17, 'methanol', 'CO'),
    (18, 'ammonium', '[NH4+]'),
    (19, 'ammonia', 'N'),
    (20, 'cyclohexane', 'C1CCCCC1'),
    (21, 'cyclohexene', 'C1=CCCCC1');

create index special_index on special using sachem (molecule) include (id);

create function found(query varchar, search search_mode = 'SUBSTRUCTURE', charge charge_mode = 'DEFAULT_AS_ANY',
        isotope isotope_mode = 'IGNORE', radical radical_mode = 'IGNORE', stereo stereo_mode = 'IGNORE',
        aromaticity aromaticity_mode = 'AUTO', tautomer tautomer_mode = 'IGNORE') returns varchar language sql as
$$
    select coalesce(string_agg(id::text, ' ' order by id), '-') from special where molecule
        operator(sachem.@>) sachem.substructure_query(query, search, charge, isotope, radical, stereo, aromaticity, tautomer);
$$;

-- substructures and exact matches
select query, found(query) as substructure, found(query, 'EXACT') as exact
    from (values ('C'), ('CC(=O)O'), ('CO'), ('N'), ('c1ccccc1'), ('C1CCCCC1'), ('C=C')) as queries (query);

-- charges
select query, found(query, charge => 'IGNORE') as ignore, found(query, charge => 'DEFAULT_AS_UNCHARGED') as uncharged,
        found(query, charge => 'DEFAULT_AS_ANY') as any
    from (values ('CC(=O)O'), ('CC(=O)[O-]'), ('N'), ('[NH4+]')) as queries (query);

-- isotopes
select query, found(query, isotope => 'IGNORE') as ignore, found(query, isotope => 'DEFAULT_AS_STANDARD') as standard,
        found(query, isotope => 'DEFAULT_AS_ANY') as any
    from (values ('CC(=O)O'), ('[13CH3]C(=O)O'), ('CO'), ('[2H]C([2H])([2H])O')) as queries (query);

-- radicals
select query, found(query, radical => 'IGNORE') as ignore, found(query, radical => 'DEFAULT_AS_STANDARD') as standard,
        found(query, radical => 'DEFAULT_AS_ANY') as any
    from (values ('C'), ('[CH3]'), ('[CH3] |^1:0|')) as queries (query);

-- stereo
select query, found(query, stereo => 'IGNORE') as ignore, found(query, stereo => 'STRICT') as strict
    from (values ('C[C@H](N)C(=O)O'), ('C[C@@H](N)C(=O)O'), ('CC(N)C(=O)O'), ('C/C=C/C'), ('C/C=C\C'), ('CC=CC'))
        as queries (query);

-- aromaticity
select query, found(query, aromaticity => 'AUTO') as auto, found(query, aromaticity => 'DETECT') as detect,
        found(query, aromaticity => 'PRESERVE') as preserve
    from (values ('c1ccccc1'), ('C1=CC=CC=C1'), ('C=C'), ('cc')) as queries (query);

-- a single bond between aromatic atoms of a molfile with aromatic bonds stays single, wherever the bonds are listed
with parts as (select E'\n  biphenylene\n\n 12 14  0  0  0  0  0  0  0  0999 V2000\n'
            || repeat(E'    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n', 12) as atoms,
        E'  1  2  4  0\n  2  3  4  0\n  3  4  4  0\n  4  5  4  0\n  5  6  4  0\n  6  1  4  0\n'
            || E'  7  8  4  0\n  8  9  4  0\n  9 10  4  0\n 10 11  4  0\n 11 12  4  0\n 12  7  4  0\n' as rings,
        E'  1  7  1  0\n  2  8  1  0\n' as singles, 'c1ccc2c(c1)-c1ccccc1-2'::varchar as query)
    select has_substructure(atoms || rings || singles || E'M  END\n', query, 'EXACT') as rings_first,
            has_substructure(atoms || singles || rings || E'M  END\n', query, 'EXACT') as singles_first
        from parts;

-- tautomers
select query, found(query, tautomer => 'IGNORE') as ignore, found(query, tautomer => 'INCHI') as inchi,
        found(query, 'EXACT', tautomer => 'INCHI') as exact
    from (values ('O=C1C=CC=CN1'), ('Oc1ccccn1')) as queries (query);

-- the function over the index gives what the operator does
select query, found(query) = (select coalesce(string_agg(compound::text, ' ' order by compound), '-')
        from substructure_search('special_index', query)) as same
    from (values ('C'), ('CC(=O)O'), ('c1ccccc1'), ('C=C')) as queries (query);

-- a molecule is tested by itself as well, without an index
select name, molecule @> substructure_query('C=C') as alkene, has_substructure(molecule, 'c1ccccc1') as benzene,
        molecule % similarity_query('CC(=O)O', 0.5) as acid, is_similar(molecule, 'CC(=O)O', 0.5) as similar
    from special where id in (1, 6, 11, 12, 13, 21) order by id;

drop function found;
drop table special;

--
-- Query bonds: a bond of a query that stands for a few types matches a bond of any of them, and a bond of a molecule
-- that stands for the same types itself.
--
create function butane(middle int) returns text language sql as
$$
    select E'\n  butane\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n'
            || repeat(E'    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n', 4)
            || E'  1  2  1  0\n  2  3' || lpad(middle::text, 3) || E'  0\n  3  4  1  0\nM  END\n';
$$;

create table bonds (id int primary key, name varchar not null, molecule text not null);

insert into bonds values
    (1, 'butane', 'CCCC'),
    (2, 'but-2-ene', 'CC=CC'),
    (3, 'but-2-yne', 'CC#CC'),
    (4, 'biphenyl', 'c1ccccc1-c1ccccc1'),
    (5, 'benzene', 'c1ccccc1'),
    (6, 'cyclohexene', 'C1=CCCCC1'),
    (7, 'o-xylene', 'Cc1ccccc1C'),
    (8, 'with a single or double bond', butane(5)),
    (9, 'with a single or aromatic bond', butane(6)),
    (10, 'with a double or aromatic bond', butane(7)),
    (11, 'with any bond', butane(8));

create index bonds_index on bonds using sachem (molecule) include (id);

select name, (select coalesce(string_agg(id::text, ' ' order by id), '-') from bonds
            where molecule operator(sachem.@>) sachem.substructure_query(query)) as found,
        (select coalesce(string_agg(id::text, ' ' order by id), '-') from bonds
            where has_substructure(molecule, query)) as tested
    from (values ('single or double', butane(5)), ('single or aromatic', butane(6)), ('double or aromatic', butane(7)),
            ('any', butane(8)), ('single', butane(1)), ('double', butane(2))) as queries (name, query);

drop table bonds;
drop function butane;
