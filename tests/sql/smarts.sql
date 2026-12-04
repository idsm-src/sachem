--
-- Searches for SMARTS patterns: what the conditions of the atoms and the bonds of a pattern mean, on a few molecules
-- made for it, and that the search functions over both kinds of indexes and the operator find the same compounds.
--
set search_path = public, sachem;

create table shapes (id int primary key, name varchar not null, molecule text not null);

insert into shapes values
    (1, 'ethanol', 'CCO'),
    (2, 'acetic acid', 'CC(=O)O'),
    (3, 'acetate', 'CC(=O)[O-]'),
    (4, 'methyl acetate', 'COC(C)=O'),
    (5, 'acetamide', 'CC(N)=O'),
    (6, 'ethylamine', 'CCN'),
    (7, 'trimethylamine', 'CN(C)C'),
    (8, 'tetramethylammonium', 'C[N+](C)(C)C'),
    (9, 'benzene', 'c1ccccc1'),
    (10, 'phenol', 'Oc1ccccc1'),
    (11, 'pyridine', 'c1ccncc1'),
    (12, 'pyrrole', 'c1cc[nH]c1'),
    (13, 'naphthalene', 'c1ccc2ccccc2c1'),
    (14, 'biphenyl', 'c1ccc(cc1)-c1ccccc1'),
    (15, 'cyclohexane', 'C1CCCCC1'),
    (16, 'cyclopropane', 'C1CC1'),
    (17, 'cyclohexene', 'C1=CCCCC1'),
    (18, 'norbornane', 'C1CC2CCC1C2'),
    (19, 'spiro[2.5]octane', 'C1CC11CCCCC1'),
    (20, 'acetonitrile', 'CC#N'),
    (21, 'nitromethane', 'C[N+](=O)[O-]'),
    (22, 'chloroform', 'ClC(Cl)Cl'),
    (23, 'sodium acetate', 'CC(=O)[O-].[Na+]'),
    (24, 'methanol with carbon 13', '[13CH3]O'),
    (25, 'methanol with deuterium', '[2H]C([2H])([2H])O'),
    (26, 'pyridine N-oxide', '[O-][n+]1ccccc1'),
    (27, 'thiophene', 'c1ccsc1'),
    (28, 'dimethyl sulfoxide', 'CS(C)=O'),
    (29, 'L-alanine', 'C[C@H](N)C(O)=O'),
    (30, 'water', 'O'),
    (31, 'methane', 'C');

create index shapes_index on shapes using sachem (molecule) include (id);

create function found(pattern varchar, stereo stereo_mode = 'IGNORE', tautomer tautomer_mode = 'IGNORE')
        returns varchar language sql as
$$
    select coalesce(string_agg(id::text, ' ' order by id), '-') from shapes
        where molecule operator(sachem.@>) sachem.substructure_query(pattern, 'SMARTS', stereo_mode => stereo,
            tautomer_mode => tautomer);
$$;

-- elements, aromatic and aliphatic atoms, lists and negations
select pattern, found(pattern)
    from (values ('C'), ('c'), ('[#6]'), ('n'), ('[N,n]'), ('[!#6;!#7;!#8]'), ('[Cl,Br]'), ('[S,s]'), ('[a;!c]'),
            ('[!C;!c;!O]'), ('[#6,#7;a]')) as patterns (pattern);

-- hydrogens, neighbours and valences; a hydrogen atom of a pattern asks its atom to have a hydrogen
select pattern, found(pattern)
    from (values ('[nH]'), ('[OH]'), ('[CH3]'), ('[CH2]'), ('[CX4;H0]'), ('[D3]'), ('[D4]'), ('[OX1]'), ('[NX3;H2]'),
            ('[h3]'), ('[#6;D0]'), ('[Cv4;D1]'), ('[#7v5]'), ('[#7v4]'), ('[nv3]'), ('[#6][H]'), ('[H]O[H]'),
            ('[H]C([H])([H])[H]'), ('N([H])[H]')) as patterns (pattern);

-- charges and isotopes
select pattern, found(pattern)
    from (values ('[+]'), ('[-]'), ('[N+]'), ('[n+]'), ('[O-]'), ('[#8;+0]'), ('[13C]'), ('[12C]'), ('[#6;!0]'),
            ('[Na+]')) as patterns (pattern);

-- rings
select pattern, found(pattern)
    from (values ('[R]'), ('[C;R]'), ('[r3]'), ('[r5]'), ('[r6]'), ('[x3]'), ('[x4]'), ('[R2]'), ('[R1;C]'),
            ('[#6;R0;D2]')) as patterns (pattern);

-- bonds
select pattern, found(pattern)
    from (values ('C=C'), ('C#N'), ('c:c'), ('c-c'), ('cc'), ('C@C'), ('C!@C'), ('*=,#*'), ('C-;@C'), ('[#6]=;@[#6]'),
            ('c!:c'), ('[#6]~[#7]'), ('C1CC1'), ('*1~*~*~*~*~1'), ('c1ccc2ccccc2c1')) as patterns (pattern);

-- recursive environments
select pattern, found(pattern)
    from (values ('[$(C=O)]'), ('[C;!$(C=O)][OH]'), ('[NX3;H2,H1;!$(NC=O)]'), ('[$([NX3](=O)=O),$([NX3+](=O)[O-])]'),
            ('[$(c1ccccc1)]'), ('[$(C[$(C=O)])]'), ('[c;$(c-c)]'), ('[C;$(C(C)C)]'), ('[!$(*~*)]'))
        as patterns (pattern);

-- functional groups
select pattern, found(pattern)
    from (values ('[CX3](=O)[OX2H1]'), ('[CX3](=O)[OX1H0-,OX2H1]'), ('[CX3](=O)[OX2H0][#6]'), ('C(=O)N'), ('c[OH]'),
            ('[CX4][OH]'), ('[SX3]=O'), ('[CX4]Cl'), ('[NX4+]')) as patterns (pattern);

-- patterns of several parts, which may be asked to lie in one part of a molecule or in different ones
select pattern, found(pattern)
    from (values ('[Na+].[O-]'), ('([Na+]).([O-])'), ('([Na+].[O-])'), ('(C).(C)'), ('(C.C)'), ('(O).(O)'), ('O.O'))
        as patterns (pattern);

-- the stereo of a pattern is not looked at
select pattern, found(pattern)
    from (values ('C[C@H](N)C(O)=O'), ('C[C@@H](N)C(O)=O'), ('CC(N)C(O)=O')) as patterns (pattern);

-- what is not supported, or no pattern
select found('C((');
select found('[^2]');
select found('[2H]O');
select found('[H][H]');
select found('C>>N');
select found('C[C@H](N)C(O)=O', stereo => 'STRICT');
select found('CC(N)C(O)=O', stereo => 'STRICT');
select found('NC=O', tautomer => 'INCHI');

-- a molecule is tested by itself as well, without an index, and the function over the index gives what the operator
-- does
select name, has_substructure(molecule, '[CX3](=O)[OX1H0-,OX2H1]', 'SMARTS') as acid,
        has_substructure(molecule, '[a]', 'SMARTS') as aromatic
    from shapes where id in (2, 3, 4, 9, 23) order by id;

select pattern, found(pattern) = (select coalesce(string_agg(compound::text, ' ' order by compound), '-')
        from substructure_search('shapes_index', pattern, 'SMARTS')) as same
    from (values ('[OH]'), ('c1ccccc1'), ('[NX3;H2,H1;!$(NC=O)]'), ('([Na+]).([O-])')) as patterns (pattern);

-- the compounds of the sample that match the patterns, by the functions over both kinds of indexes and by the operator
select p.pattern, f.count, left(f.compounds, 8) as compounds, f = i as index, f = o as operator
    from (values (1, '[CX3](=O)[OX2H1]'), (2, '[NX3;H2,H1;!$(NC=O)]'), (3, '[#6][CX3](=O)[#6]'), (4, 'c1ccccc1'),
                (5, '[$([NX3](=O)=O),$([NX3+](=O)[O-])][!#8]'), (6, '[F,Cl,Br,I]'), (7, 'c[F,Cl,Br,I]'), (8, '[nH]'),
                (9, '[NX4+]'), (10, '[OX2H][CX4]'), (11, 'c1ccc2[nH]ccc2c1'), (12, '[R2]'), (13, '[r5;!c]'),
                (14, '*@;!:*'), (15, '[#7,#8;!H0]'), (16, '[CX3]=[CX3][CX3]=[OX1]'), (17, '[#16X4](=[OX1])(=[OX1])'),
                (18, '[C;$(C[OH]);!$(C=O)]'), (19, '[!#6;!#7;!#8;!#1]'), (20, 'C1CCC2CCCCC2C1'), (21, '[#6]~[#7]~[#8]'),
                (22, '(Cl).(Cl)'), (23, '[v5,v6;!#6]'), (24, '[D4;!C]'), (25, '[#6][H]'), (26, '*'))
            as p (id, pattern),
        lateral (select count(*), md5(coalesce(string_agg(compound::text, ',' order by compound), '')) as compounds
            from substructure_search('molecules_config', p.pattern, 'SMARTS')) f,
        lateral (select count(*), md5(coalesce(string_agg(compound::text, ',' order by compound), '')) as compounds
            from substructure_search('molecules_index', p.pattern, 'SMARTS')) i,
        lateral (select count(*), md5(coalesce(string_agg(m.id::text, ',' order by m.id), '')) as compounds
            from molecules m where m.molfile @> substructure_query(p.pattern, 'SMARTS')) o
    order by p.id;

drop function found;
drop table shapes;
