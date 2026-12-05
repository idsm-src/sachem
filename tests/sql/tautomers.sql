--
-- Searches with tautomers: a molecule is found when any of the tautomers of the query matches it, however the tautomers
-- are searched (at once, as one molecule that stands for them all, or one by one).
--
set search_path = public, sachem;

create table forms (id int primary key, name varchar not null, molecule text not null);

insert into forms values
    (1, 'pyridin-2-one', 'O=C1C=CC=CN1'),
    (2, 'pyridin-2-ol', 'Oc1ccccn1'),
    (3, '1-methylpyridin-2-one', 'CN1C=CC=CC1=O'),
    (4, '2-methoxypyridine', 'COc1ccccn1'),
    (5, 'pyridin-4-one', 'O=C1C=CNC=C1'),
    (6, 'pyridin-4-ol', 'Oc1ccncc1'),
    (7, 'acetylacetone', 'CC(=O)CC(C)=O'),
    (8, 'enol of acetylacetone', 'CC(O)=CC(C)=O'),
    (9, '3,3-dimethylpentane-2,4-dione', 'CC(=O)C(C)(C)C(C)=O'),
    (10, 'acetamide', 'CC(N)=O'),
    (11, 'ethanimidic acid', 'CC(O)=N'),
    (12, 'N,N-dimethylacetamide', 'CC(=O)N(C)C'),
    (13, 'uracil', 'O=C1C=CNC(=O)N1'),
    (14, 'pyrimidine-2,4-diol', 'Oc1ccnc(O)n1'),
    (15, '4-methyl-1H-imidazole', 'Cc1c[nH]cn1'),
    (16, '5-methyl-1H-imidazole', 'Cc1cnc[nH]1'),
    (17, '1,4-dimethylimidazole', 'Cc1cn(C)cn1'),
    (18, 'cyclohexanone', 'O=C1CCCCC1'),
    (19, 'cyclohexen-1-ol', 'OC1=CCCCC1'),
    (20, 'phenol', 'Oc1ccccc1'),
    (21, 'cyclohexa-2,4-dien-1-one', 'O=C1C=CC=CC1'),
    (22, 'acetic acid', 'CC(=O)O'),
    (23, 'acetate', 'CC(=O)[O-]'),
    (24, 'methyl acetate', 'COC(C)=O'),
    (25, 'nitroethane', 'CC[N+](=O)[O-]'),
    (26, 'aci-nitroethane', 'CC=[N+](O)[O-]'),
    (27, 'barbituric acid', 'O=C1CC(=O)NC(=O)N1'),
    (28, 'enol of barbituric acid', 'OC1=CC(=O)NC(=O)N1'),
    (29, 'guanine', 'Nc1nc2[nH]cnc2c(=O)[nH]1'),
    (30, 'enol of guanine', 'Nc1nc(O)c2nc[nH]c2n1'),
    (31, 'guanidine', 'NC(N)=N'),
    (32, 'guanidinium', 'NC(N)=[NH2+]'),
    (33, 'alanine', 'C[C@H](N)C(O)=O'),
    (34, 'alanine, the other one', 'C[C@@H](N)C(O)=O'),
    (35, 'alanine zwitterion', 'C[C@H]([NH3+])C([O-])=O'),
    (36, '(E)-pent-3-en-2-one', 'C/C=C/C(C)=O'),
    (37, '(Z)-pent-3-en-2-one', 'C/C=C\C(C)=O'),
    (38, 'benzene', 'c1ccccc1'),
    (39, 'pyridine', 'c1ccncc1'),
    (40, 'hexane', 'CCCCCC');

create index forms_index on forms using sachem (molecule) include (id);

create function found(query varchar, search search_mode = 'SUBSTRUCTURE', charge charge_mode = 'DEFAULT_AS_ANY',
        isotope isotope_mode = 'IGNORE', radical radical_mode = 'IGNORE', stereo stereo_mode = 'IGNORE',
        aromaticity aromaticity_mode = 'AUTO', tautomer tautomer_mode = 'IGNORE') returns varchar language sql as
$$
    select coalesce(string_agg(id::text, ' ' order by id), '-') from forms where molecule
        operator(sachem.@>) sachem.substructure_query(query, search, charge, isotope, radical, stereo, aromaticity, tautomer);
$$;

-- every molecule as a query: without its tautomers, with them, and with them exactly
select id, name, found(molecule) as ignore, found(molecule, tautomer => 'INCHI') as inchi,
        found(molecule, 'EXACT', tautomer => 'INCHI') as exact
    from forms order by id;

-- substructures in which tautomers differ
select query, found(query) as ignore, found(query, tautomer => 'INCHI') as inchi
    from (values ('NC=O'), ('OC=N'), ('O=CCC=O'), ('OC=CC=O'), ('C=CO'), ('CC=O'), ('O=CNC=O'), ('c1c[nH]cn1'),
            ('Cc1c[nH]cn1'), ('O=c1cccc[nH]1'), ('Oc1ccccn1'), ('NC(N)=N'), ('C[N+](=O)[O-]'), ('NC(=O)N'), ('OC(=O)C'),
            ('O=C1C=CC=CC1'), ('*C(*)=O'), ('[H]OC=N'), ('[H]N([H])C=O')) as queries (query);

-- hydrogens that a query has written as atoms: they stay on their atoms, or, when the mode says so, move with the
-- others, and the atoms of their tautomeric group have to have so many hydrogens in the tautomer that is found
select query, found(query, tautomer => 'INCHI') as inchi, found(query, tautomer => 'INCHI_ALL_HYDROGENS') as all,
        found(query, 'EXACT', tautomer => 'INCHI_ALL_HYDROGENS') as exact
    from (values ('NC=O'), ('[H]NC=O'), ('[H]N([H])C=O'), ('[H]OC=N'), ('[H]OC=N[H]'), ('CC(=O)N([H])[H]'),
            ('[H]n1cnc(C)c1'), ('Cc1c[nH]cn1'), ('[H]N([H])C(N)=N'), ('[H]C([H])([H])C(N)=O')) as queries (query);

-- where the hydrogens are matched as atoms, as for a query with an atom that matches any atom, a hydrogen of the
-- molecule that an atom of the query is mapped to is none that a written hydrogen is matched with too
select molecule, query, has_substructure(molecule, query, tautomer_mode => 'INCHI') as inchi,
        has_substructure(molecule, query, tautomer_mode => 'INCHI_ALL_HYDROGENS') as all
    from (values ('CC(N)=O', '[H]N(*)C(C)=O'), ('CC(=O)NC', '[H]N(*)C(C)=O'), ('CC(=O)N(C)C', '[H]N(*)C(C)=O'),
            ('CC(=O)[NH-]', '[H]N(*)C(C)=O'), ('CC(O)=N', '[H]N(*)C(C)=O'), ('NC(=O)S', '*C(=O)N([H])*'),
            ('[NH-]C(=O)S', '*C(=O)N([H])*'), ('CNC(=O)S', '*C(=O)N([H])*')) as pairs (molecule, query);

-- written hydrogens move between the heteroatoms of their group only: a carbon atom of a group (of the keto-enol
-- tautomerism) has hydrogens of its own in every tautomer, which satisfy no hydrogen written on a heteroatom
select molecule, query, has_substructure(molecule, query, tautomer_mode => 'INCHI') as inchi,
        has_substructure(molecule, query, tautomer_mode => 'INCHI_ALL_HYDROGENS') as all
    from (values ('CCC(=O)NC', 'CCC(=O)N([H])C'), ('CCC(O)=NC', 'CCC(=O)N([H])C'), ('CCC(=O)N(C)C', 'CCC(=O)N([H])C'),
            ('CCC(OC)=NC', 'CCC(=O)N([H])C'), ('CC=C(O)N(C)C', 'CCC(=O)N([H])C'), ('OC1=NCCCC1', 'O=C1CCCCN1[H]'),
            ('O=C1CCCCN1C', 'O=C1CCCCN1[H]'), ('COC1=NCCCC1', 'O=C1CCCCN1[H]'), ('CC(O)=CC(C)=O', '[H]OC(C)=CC(C)=O'),
            ('CC(=O)CC(C)=O', '[H]OC(C)=CC(C)=O'), ('COC(C)=CC(C)=O', '[H]OC(C)=CC(C)=O')) as pairs (molecule, query);

-- the charges, of which some move with the mobile hydrogens
select query, found(query, charge => 'IGNORE', tautomer => 'INCHI') as ignore,
        found(query, charge => 'DEFAULT_AS_UNCHARGED', tautomer => 'INCHI') as uncharged,
        found(query, charge => 'DEFAULT_AS_ANY', tautomer => 'INCHI') as any
    from (values ('CC(=O)O'), ('CC(=O)[O-]'), ('CC[N+](=O)[O-]'), ('CC=[N+](O)[O-]'), ('NC(N)=N'), ('NC(N)=[NH2+]'),
            ('CC(N)C(O)=O'), ('CC([NH3+])C([O-])=O'), ('[O-]c1ccccn1'), ('O=C1C=CC=C[N-]1')) as queries (query);

-- the stereo, next to the bonds in which the tautomers differ and on them
select query, found(query, stereo => 'STRICT') as ignore, found(query, stereo => 'STRICT', tautomer => 'INCHI') as inchi
    from (values ('C[C@H](N)C(O)=O'), ('C[C@@H](N)C(O)=O'), ('CC(N)C(O)=O'), ('C/C=C/C(C)=O'), ('C/C=C\C(C)=O'),
            ('CC=CC(C)=O'), ('C[C@H](N)C(N)=O')) as queries (query);

-- the function over the index gives what the operator does
select query, found(query, tautomer => 'INCHI') = (select coalesce(string_agg(compound::text, ' ' order by compound),
            '-') from substructure_search('forms_index', query, 'SUBSTRUCTURE', 'DEFAULT_AS_ANY', 'IGNORE', 'IGNORE',
            'IGNORE', 'AUTO', 'INCHI')) as same
    from (values ('NC=O'), ('O=CCC=O'), ('c1c[nH]cn1'), ('O=c1cccc[nH]1')) as queries (query);

-- a molecule is tested by itself as well, without an index
select name, has_substructure(molecule, 'NC=O', tautomer_mode => 'INCHI') as amide,
        has_substructure(molecule, 'OC=CC=O', tautomer_mode => 'INCHI') as dione
    from forms where id in (7, 8, 9, 10, 11, 12, 13, 14) order by id;

-- the compounds of the sample that have any tautomer of the queries, by the function and by the operator, in the modes
-- of the searches
select mode, count(*) as queries, sum(hits) as hits, bool_and(index_compounds = operator_compounds) as operator,
        md5(string_agg(query || ':' || index_compounds, ',' order by query)) as compounds
    from (values ('defaults', 'DEFAULT_AS_ANY', 'IGNORE'), ('uncharged', 'DEFAULT_AS_UNCHARGED', 'IGNORE'),
                ('no charges', 'IGNORE', 'IGNORE'), ('stereo', 'DEFAULT_AS_ANY', 'STRICT'))
            as modes (mode, charge, stereo),
        (select smiles as query from queries
            union values ('NC=O'), ('OC=N'), ('O=CCC=O'), ('OC=CC=O'), ('C=CO'), ('O=CNC=O'), ('c1c[nH]cn1'),
                ('O=c1cccc[nH]1'), ('Oc1ccccn1'), ('NC(N)=N'), ('C[N+](=O)[O-]'), ('NC(=O)N'), ('CC(=O)[O-]'),
                ('O=C1CC(=O)NC(=O)N1'), ('Nc1ncnc2[nH]cnc12'), ('O=c1cc[nH]c(=O)[nH]1'), ('CC(=O)CC(C)=O'),
                ('O=C1C=CC(=O)C=C1'), ('Oc1ccc(O)cc1'), ('c1nnn[nH]1'), ('NC(N)=S'), ('CC(=O)Nc1ccccc1'),
                ('C[C@H](N)C(O)=O'), ('OC(=O)C=CC(O)=O'), ('NS(=O)(=O)c1ccccc1')) q,
        lateral (select count(*) as hits,
                coalesce(string_agg(compound::text, ' ' order by compound), '') as index_compounds
            from substructure_search('molecules_index', q.query, 'SUBSTRUCTURE', modes.charge::charge_mode, 'IGNORE',
                'IGNORE', modes.stereo::stereo_mode, 'AUTO', 'INCHI')) i,
        lateral (select coalesce(string_agg(m.id::text, ' ' order by m.id), '') as operator_compounds
            from molecules m where m.molfile @> substructure_query(q.query, 'SUBSTRUCTURE', modes.charge::charge_mode,
                'IGNORE', 'IGNORE', modes.stereo::stereo_mode, 'AUTO', 'INCHI')) o
    group by mode order by mode;

drop function found;
drop table forms;


--
-- A molecule whose tautomerism has parts that do not depend on each other, like the amide groups of a peptide, has a
-- tautomer for every choice of what its parts can have, which are too many to be taken one by one.
--
create table chains (id int primary key, name varchar not null, molecule text not null);

insert into chains values
    (1, 'heptaglycine', 'NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
    (2, 'with an imidic acid', 'NCC(=O)NCC(O)=NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
    (3, 'with three imidic acids', 'NCC(O)=NCC(=O)NCC(O)=NCC(=O)NCC(=O)NCC(O)=NCC(O)=O'),
    (4, 'with a methyl imidate', 'NCC(=O)NCC(OC)=NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
    (5, 'with two methyl imidates', 'NCC(OC)=NCC(=O)NCC(=O)NCC(OC)=NCC(=O)NCC(=O)NCC(O)=O'),
    (6, 'with a methylated amide', 'NCC(=O)NCC(=O)N(C)CC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
    (7, 'with a methylated amide and a methyl imidate', 'NCC(=O)NCC(=O)N(C)CC(=O)NCC(OC)=NCC(=O)NCC(=O)NCC(O)=O'),
    (8, 'with an amide that is no amide', 'NCC(=O)NCC(O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
    (9, 'with an imidate methylated at both atoms', 'NCC(=O)NCC(OC)N(C)CC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
    (10, 'hexaglycine', 'NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
    (11, 'a peptide of other amino acids',
        'CC(C)CC(NC(=O)C(C)NC(=O)C(CO)NC(=O)CNC(=O)C(N)Cc1ccccc1)C(=O)NC(CC(N)=O)C(=O)NC(C)C(O)=O'),
    (12, 'the same with imidic acids',
        'CC(C)CC(N=C(O)C(C)NC(=O)C(CO)N=C(O)CNC(=O)C(N)Cc1ccccc1)C(O)=NC(CC(O)=N)C(=O)NC(C)C(O)=O');

create index chains_index on chains using sachem (molecule) include (id);

create function found(query varchar, tautomer tautomer_mode = 'INCHI') returns varchar language sql as
$$
    select coalesce(string_agg(id::text, ' ' order by id), '-') from chains
        where molecule operator(sachem.@>) sachem.substructure_query(query, tautomer_mode => tautomer);
$$;

select id, name, found(molecule, 'IGNORE') as ignore, found(molecule) as inchi from chains order by id;

select query, found(query, 'IGNORE') as ignore, found(query) as inchi
    from (values ('CC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
            ('CC(O)=NCC(O)=NCC(O)=NCC(O)=NCC(O)=NCC(O)=NCC(O)=O'), ('COC(C)=NCC(=O)NCC(=O)NCC(OC)=NC'),
            ('CC(=O)N(C)CC(=O)NCC(OC)=NC'), ('CC(=O)NCC(=O)NCC(=O)NCC(N)=O'),
            ('NC(=O)CC(NC(=O)C(CC(C)C)NC(=O)C(C)NC(=O)C(CO)NC(=O)CNC(=O)CN)C(=O)NCC(O)=O')) as queries (query);

-- hydrogens written as atoms that move with the others: the atoms of the group of every amide have to have its
-- hydrogen, which the tautomers would have in too many places to be searched one by one
select query, found(query) as inchi, found(query, 'INCHI_ALL_HYDROGENS') as all
    from (values ('CC(=O)N([H])CC(=O)N([H])CC(=O)N([H])CC(=O)N([H])CC(=O)N([H])CC(=O)N([H])CC(O)=O'),
            ('[H]N([H])CC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(O)=O'),
            ('NC(=O)CC(N([H])C(=O)C(CC(C)C)N([H])C(=O)C(C)N([H])C(=O)C(CO)N([H])C(=O)CN)C(=O)N([H])CC(O)=O'))
        as queries (query);

-- whole molecules: the tautomers of a peptide are far too many to be searched one by one, so a whole peptide is searched
-- as one molecule too, which has to have the hydrogens where a tautomer has them
select id, name, (select coalesce(string_agg(other.id::text, ' ' order by other.id), '-') from chains as other
            where other.molecule operator(sachem.@>) sachem.substructure_query(chains.molecule, 'EXACT',
                    tautomer_mode => 'INCHI')) as exact
    from chains order by id;

drop function found;
drop table chains;
