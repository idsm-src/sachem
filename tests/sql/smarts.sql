--
-- Searches for SMARTS patterns: what the conditions of the atoms and the bonds of a pattern mean, on a few molecules
-- made for it, the stereo included, and that the search functions over both kinds of indexes and the operator find the
-- same compounds.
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

-- the stereo of a pattern is looked at only in a strict search
select pattern, found(pattern), found(pattern, 'STRICT') as strict
    from (values ('C[C@H](N)C(O)=O'), ('C[C@@H](N)C(O)=O'), ('C[C@@?H](N)C(O)=O'), ('CC(N)C(O)=O'))
        as patterns (pattern);

-- what is not supported, or no pattern
select found('C((');
select found('[^2]');
select found('[2H]O');
select found('[H][H]');
select found('C>>N');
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

-- and likewise with the stereo of the patterns looked at
select p.pattern, f.count, left(f.compounds, 8) as compounds, f = i as index, f = o as operator
    from (values (1, 'N[C@@H](C)C(=O)O'), (2, 'N[C@H](C)C(=O)O'), (3, 'N[C@@?H](C)C(=O)O'), (4, 'NC(C)C(=O)O'),
                (5, 'C[C@H](O)C'), (6, 'c[C@H](C)N'), (7, 'C/C=C/C'), (8, 'C/C=C\C'), (9, 'C/C=C/?C'), (10, 'CC=CC'),
                (11, '[#6]/[#6]=[#6]/[#6]=O'), (12, 'C[S@](=O)C'), (13, '[C@@]1(C)(O)CCCC1'),
                (14, '[$([C@@H](O)(C)C)]'))
            as p (id, pattern),
        lateral (select count(*), md5(coalesce(string_agg(compound::text, ',' order by compound), '')) as compounds
            from substructure_search('molecules_config', p.pattern, 'SMARTS', 'DEFAULT_AS_ANY', 'IGNORE', 'IGNORE',
                'STRICT')) f,
        lateral (select count(*), md5(coalesce(string_agg(compound::text, ',' order by compound), '')) as compounds
            from substructure_search('molecules_index', p.pattern, 'SMARTS', 'DEFAULT_AS_ANY', 'IGNORE', 'IGNORE',
                'STRICT')) i,
        lateral (select count(*), md5(coalesce(string_agg(m.id::text, ',' order by m.id), '')) as compounds
            from molecules m where m.molfile @> substructure_query(p.pattern, 'SMARTS', stereo_mode => 'STRICT')) o
    order by p.id;

drop function found;
drop table shapes;


--
-- The stereo of the patterns, in strict searches: the molecules have an atom or a bond in both configurations and
-- without any.
--
create table configurations (id int primary key, name varchar not null, molecule text not null);

insert into configurations values
    (1, 'L-alanine', 'C[C@H](N)C(O)=O'),
    (2, 'D-alanine', 'C[C@@H](N)C(O)=O'),
    (3, 'alanine', 'CC(N)C(O)=O'),
    (4, 'bromochlorofluoroiodomethane', 'F[C@](Cl)(Br)I'),
    (5, 'its mirror image', 'F[C@@](Cl)(Br)I'),
    (6, 'the same without stereo', 'FC(Cl)(Br)I'),
    (7, 'ethyl methyl sulfoxide', 'C[S@](=O)CC'),
    (8, 'its mirror image', 'C[S@@](=O)CC'),
    (9, 'trans-1,2-dimethylcyclohexane', 'C[C@H]1CCCC[C@@H]1C'),
    (10, 'cis-1,2-dimethylcyclohexane', 'C[C@H]1CCCC[C@H]1C'),
    (11, '(E)-but-2-ene', 'C/C=C/C'),
    (12, '(Z)-but-2-ene', 'C/C=C\C'),
    (13, 'but-2-ene', 'CC=CC'),
    (14, '(E)-1-chloro-2-fluoroethene', 'F/C=C/Cl'),
    (15, '(Z)-1-chloro-2-fluoroethene', 'F/C=C\Cl'),
    (16, '(E)-acetaldoxime', 'C/C=N/O'),
    (17, '(Z)-acetaldoxime', 'C/C=N\O'),
    (18, '(2E,4Z)-hexa-2,4-diene', 'C/C=C/C=C\C'),
    (19, 'an allene', 'OC(Cl)=[C@]=C(C)F'),
    (20, 'its mirror image', 'OC(Cl)=[C@@]=C(C)F'),
    (21, 'the same without stereo', 'OC(Cl)=C=C(C)F'),
    (22, '1-chlorobuta-1,2-diene', 'CC=[C@]=CCl'),
    (23, 'its mirror image', 'CC=[C@@]=CCl'),
    (24, '(E)-hexa-2,3,4-triene', 'C/C=C=C=C/C');

-- allenes given by the places of their atoms in space: the neighbours of one end of the cumulated double bonds lie in
-- the plane xy, those of the other end in the plane xz; the second one has an end in a ring
insert into configurations values (25, 'an allene in space', $$
  test

  7  6  0  0  0  0  0  0  0  0999 V2000
   -1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -2.0000   -1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    1.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000   -1.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  2  3  2  0
  1  4  1  0
  1  5  1  0
  3  6  1  0
  3  7  1  0
M  END
$$);
insert into configurations values (26, 'an allene with a ring in space', $$
  test

  8  8  0  0  0  0  0  0  0  0999 V2000
   -1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.0000    1.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -2.0000   -1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.7500 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000   -0.7500 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.9000    0.0000   -1.6000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  2  3  2  0
  1  4  1  0
  1  5  1  0
  3  6  1  0
  3  7  1  0
  6  7  1  0
  7  8  1  0
M  END
$$);

create index configurations_index on configurations using sachem (molecule) include (id);

create function found(pattern varchar, stereo stereo_mode = 'STRICT') returns varchar language sql as
$$
    select coalesce(string_agg(id::text, ' ' order by id), '-') from configurations
        where molecule operator(sachem.@>) sachem.substructure_query(pattern, 'SMARTS', stereo_mode => stereo);
$$;

insert into configurations values
    (27, '(Z)-hexa-2,3,4-triene', 'C/C=C=C=C\C'),
    (28, 'hexa-2,3,4-triene', 'CC=C=C=CC');

-- atoms with four neighbours, of which a hydrogen or a lone pair need not be written; the neighbours are taken in the
-- order in which the pattern has them
select pattern, found(pattern)
    from (values ('C[C@H](N)C(O)=O'), ('C[C@@H](N)C(O)=O'), ('N[C@@H](C)C(O)=O'), ('[C@@H](C)(N)C(O)=O'),
            ('C[C@](N)C(O)=O'), ('C[C@]([H])(N)C(O)=O'), ('[H][C@](C)(N)C(O)=O'), ('C[C@TH1H](N)C(O)=O'),
            ('C[C@TH2H](N)C(O)=O'), ('CC(N)C(O)=O'), ('F[C@](Cl)(Br)I'), ('Cl[C@](F)(Br)I'), ('F[C@](Cl)Br'),
            ('F[C@](Cl)I'), ('[C@](Cl)(Br)I'), ('C[S@](=O)CC'), ('O=[S@](C)CC'), ('C[C@H]1CCCC[C@@H]1C'),
            ('C[C@@H]1CCCC[C@H]1C'), ('C[C@H]1CCCC[C@H]1C'), ('C[C@@H]1CCCC[C@@H]1C'), ('C[C@H]1CCCCC1C'))
        as patterns (pattern);

-- a configuration or none, not a configuration, either configuration, and the configuration of an atom of a recursive
-- environment
select pattern, found(pattern)
    from (values ('C[C@?H](N)C(O)=O'), ('C[C@@?H](N)C(O)=O'), ('C[C;!@;H1](N)C(O)=O'), ('C[C;@,@@;H1](N)C(O)=O'),
            ('C[C;!@;!@@;H1](N)C(O)=O'), ('F[C@?](Cl)(Br)I'), ('F[C@,Si@@](Cl)(Br)I'), ('F[$([C@](Cl)(Br)I)]'),
            ('[$([C@](F)(Cl)(Br)I)]'), ('C[S@?](=O)CC')) as patterns (pattern);

-- double bonds: the directions of the bonds at a double bond say on which sides of it the neighbours are
select pattern, found(pattern)
    from (values ('C/C=C/C'), ('C/C=C\C'), ('C(/C)=C/C'), ('C(\C)=C/C'), ('CC=CC'), ('C/?C=C/C'), ('C/C=C\?C'),
            ('C/C=C!/C'), ('C/C=C!/!\C'), ('C/C=C/,\C'), ('F/C=C/Cl'), ('Cl\C=C\F'), ('F/C=C\Cl'),
            ('[H]/C(F)=C/Cl'), ('[H]/C(F)=C(/[H])Cl'), ('F/C=C'), ('C/C=N/O'), ('C/C=N\O'), ('C/C=C/C=C\C'),
            ('C/C=C\C=C\C'), ('C/C=C/C=C/C'), ('[$(C/C=C\C)]C')) as patterns (pattern);

-- allenes: the neighbours of the ends of the cumulated double bonds are taken end by end
select pattern, found(pattern)
    from (values ('OC(Cl)=[C@AL1]=C(C)F'), ('OC(Cl)=[C@AL2]=C(C)F'), ('OC(Cl)=[C@]=C(C)F'), ('OC(Cl)=[C@@]=C(C)F'),
            ('ClC(O)=[C@AL1]=C(C)F'), ('ClC(O)=[C@AL2]=C(F)C'), ('FC(C)=[C@AL1]=C(O)Cl'), ('OC(=[C@AL1]=C(C)F)Cl'),
            ('OC(Cl)=[C@?]=C(C)F'), ('OC(Cl)=[C;!@AL1]=C(C)F'), ('OC(Cl)=C=C(C)F'), ('OC=[C@AL1]=C(C)F'),
            ('ClC=[C@AL1]=C(C)F'), ('C=[C@AL1]=C(C)F'), ('CC=[C@AL1]=CCl'), ('C(C)=[C@AL1]=CCl'),
            ('[H]C(C)=[C@AL1]=C([H])Cl'), ('CC([H])=[C@AL1]=C([H])Cl')) as patterns (pattern);

-- a neighbour that closes a ring with an end comes where the ring closure is written
select pattern, found(pattern)
    from (values ('FC(Cl)=[C@AL1]=C1CC1C'), ('FC(Cl)=[C@AL2]=C1CC1C'), ('CC1CC1=[C@AL1]=C(F)Cl'),
            ('C1(C)CC1=[C@AL1]=C(F)Cl'), ('C1C(C)C1=[C@AL1]=C(F)Cl'), ('C1C(C)C1=[C@AL2]=C(F)Cl'),
            ('FC(Cl)=[C@AL1]=C(C1)C1C'), ('FC(Cl)=[C@AL2]=C(C1C)C1')) as patterns (pattern);

-- an odd number of cumulated double bonds has the configurations of a double bond, which the directions of the bonds
-- at the atoms at their ends tell
select pattern, found(pattern)
    from (values ('C/C=C=C=C/C'), ('C/C=C=C=C\C'), ('C\C=C=C=C\C'), ('C(\C)=C=C=C/C'), ('C(=C=C\C)=C/C'),
            ('CC=C=C=CC'), ('C/?C=C=C=C/C'), ('C/C=C=C=C\?C'), ('[H]/C(C)=C=C=C/C'), ('C/C=C=C=CC'),
            ('C/C=C=C=C=C/C')) as patterns (pattern);

-- the stereo of cumulated double bonds in recursive environments, also in those that have an environment
select pattern, found(pattern)
    from (values ('[$(OC(Cl)=[C@AL1]=C(C)F)]'), ('[$(OC(Cl)=[C@AL2]=C(C)F)]'), ('[$([$(OC(Cl)=[C@AL1]=C(C)F)])]'),
            ('[$([N;$(OC(Cl)=[C@AL1]=C(C)F)]),$(OC(Cl)=[C@AL2]=C(C)F)]'), ('Cl[$(C(O)=[C@AL1]=C(C)F)]'),
            ('[$(C/C=C=C=C/C)]'), ('[$(C/C=C=C=C\C)]'), ('[$(C(\C)=C=C=C/C)]=C')) as patterns (pattern);

-- a search that is not strict does not look at any of it
select pattern, found(pattern, 'IGNORE')
    from (values ('C[C@H](N)C(O)=O'), ('C/C=C\C'), ('OC(Cl)=[C@AL1]=C(C)F'), ('C[C@H](N)')) as patterns (pattern);

-- the stereo that is not supported
select found('C[C@H](N)');
select found('C[C@AL1](N)C(O)=O');
select found('F[C@TH3](Cl)(Br)I');
select found('F[Co@OH1](F)(F)(F)(F)F');
select found('F[P@](F)(F)(F)F');
select found('C1=CCCCCCC/1');
select found('C/C=C=C=C1.C/1');
select found('C/C=C=C=C/,\C');

-- molecules given as SMILES: the stereo of cumulated double bonds is read from the text where the parser of the
-- molecules does not read it right, which are an allene with an end atom at a ring closure or with its neighbours
-- around the double bond of its first end atom, and cumulated bonds with directions that are written from their middle;
-- the first seven texts are one enantiomer, as are the three after the two of its mirror image
select query, (select coalesce(string_agg(id::text, ' ' order by id), '-') from configurations
            where molecule operator(sachem.@>)
                    sachem.substructure_query(query, 'EXACT', stereo_mode => 'STRICT')) as exact
    from (values ('C1C(=[C@]=C(F)Cl)C1C'), ('FC(Cl)=[C@@]=C1CC1C'), ('CC1CC1=[C@]=C(F)Cl'), ('C1(C)CC1=[C@]=C(F)Cl'),
            ('C1C(C)C1=[C@@]=C(F)Cl'), ('FC(=[C@@]=C1CC1C)Cl'), ('FC(Cl)=[C@AL2]=C1CC1C'), ('CC1CC1=[C@@]=C(F)Cl'),
            ('FC(=[C@@]=C1C(C1)C)Cl'), ('C/C=C=C=C/C'), ('C(=C=C\C)=C/C'), ('C(=C\C)=C=C/C'), ('C(=C=C/C)=C/C'))
        as queries (query);

-- a molecule is tested by itself as well
select name, has_substructure(molecule, 'C[C@H](N)C(O)=O', 'SMARTS', stereo_mode => 'STRICT') as strict,
        has_substructure(molecule, 'C[C@H](N)C(O)=O', 'SMARTS') as plain
    from configurations where id in (1, 2, 3) order by id;

drop function found;
drop table configurations;
