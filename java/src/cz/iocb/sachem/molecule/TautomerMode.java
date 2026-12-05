package cz.iocb.sachem.molecule;



/*
 * Whether a query is searched with its tautomers, which are those of InChI: the tautomers differ in the hydrogens of
 * the atoms of its tautomeric groups and in the bonds that alternate with them. INCHI takes a hydrogen that the query
 * has written as an atom for one that stays where it is written; INCHI_ALL_HYDROGENS lets such hydrogens of the
 * heteroatoms of the groups move as the others do, between the heteroatoms of their group (see
 * Tautomerism.holdsWrittenHydrogens).
 */
public enum TautomerMode
{
    IGNORE, INCHI, INCHI_ALL_HYDROGENS
}
