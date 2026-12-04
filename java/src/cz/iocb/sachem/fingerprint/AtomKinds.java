package cz.iocb.sachem.fingerprint;

import java.util.Arrays;
import cz.iocb.sachem.molecule.Molecule;
import cz.iocb.sachem.molecule.Molecule.BondType;
import cz.iocb.sachem.molecule.SmartsQuery;



/*
 * The kinds of the atoms of a molecule: what an atom is by itself, as the conditions of a SMARTS pattern ask about it.
 *
 * A kind is the element of an atom with whether the atom is aromatic (has an aromatic bond) and lies on a cycle, the
 * numbers of its hydrogens and of its other neighbours, and its charge. An index keeps the kinds of the atoms of a
 * molecule as terms of a field, each kind once, so that a search for a pattern can leave out the molecules that have
 * no atom of the kinds that an atom of the pattern can match. An atom whose numbers do not fit a kind has the kind of
 * its element that says nothing more, which stands for any atom of the element.
 *
 * The field keeps the marks of a molecule too, which are no kinds of atoms: one that every molecule with marks has;
 * those that say that the molecule has at least so many atoms, or bonds, with a configuration, for a few numbers, so
 * that a search for a pattern with atoms or bonds that only an atom or a bond with a configuration matches leaves out
 * the molecules that have fewer of them; and one that says that the molecule has a query bond itself, a bond that
 * stands for a few types, which a query bond of a query matches without the molecule having the features of a
 * molecule with a bond of one of the types.
 */
public class AtomKinds
{
    /* a term that is a mark of a molecule */
    private static final int MARK = 1 << 24;
    private static final int MARK_ATOMS = 1 << 8;
    private static final int MARK_BONDS = 2 << 8;
    private static final int MARK_QUERY_BONDS = 3 << 8;

    /* the numbers of configurations that a molecule is marked to have at least */
    private static final int[] MARK_COUNTS = { 1, 2, 3, 4, 6, 8, 12, 16 };

    private static final int AROMATIC = 1 << 7;
    private static final int RING = 1 << 8;
    private static final int HYDROGENS = 9;
    private static final int DEGREE = 13;
    private static final int CHARGE = 17;
    private static final int UNKNOWN = 1 << 21;


    /* the kinds of the atoms of a molecule whose atoms are its atoms other than hydrogens and have their charges */
    public static int[] getKinds(Molecule molecule)
    {
        boolean[] bridges = CRNGFingerprint.findBridges(molecule);
        int[] kinds = new int[molecule.getAtomCount()];
        int count = 0;

        for(int atom = 0; atom < molecule.getAtomCount(); atom++)
        {
            int number = molecule.getAtomNumber(atom);

            if(number == Molecule.AtomType.H)
                continue;

            int[] bonded = molecule.getBondedAtoms(atom);
            int hydrogens = molecule.getAtomHydrogenCount(atom) & 0xff;
            int charge = molecule.getAtomFormalCharge(atom);
            int kind = Math.max(number, 0);

            if(hydrogens > 15 || bonded.length > 15 || charge < -8 || charge > 7)
            {
                kinds[count++] = kind | UNKNOWN;
                continue;
            }

            for(int other : bonded)
            {
                int bond = molecule.getBond(atom, other);

                if(molecule.getBondType(bond) == BondType.AROMATIC)
                    kind |= AROMATIC;

                if(!bridges[bond])
                    kind |= RING;
            }

            kinds[count++] = kind | hydrogens << HYDROGENS | bonded.length << DEGREE | (charge + 8) << CHARGE;
        }

        Arrays.sort(kinds, 0, count);

        int size = 0;

        for(int i = 0; i < count; i++)
            if(i == 0 || kinds[i] != kinds[i - 1])
                kinds[size++] = kinds[i];

        return Arrays.copyOf(kinds, size);
    }


    /*
     * The marks of a molecule that has its stereo: the mark that it has them, one for every number of the marked ones
     * that it has at least so many atoms, or bonds, with a configuration, and the mark of a molecule with a query
     * bond.
     */
    public static int[] getMarks(Molecule molecule)
    {
        int atoms = 0;
        int bonds = 0;
        boolean query = false;

        for(int bond = 0; bond < molecule.getBondCount(); bond++)
            if(molecule.getBondType(bond) > BondType.AROMATIC)
                query = true;

        for(int atom = 0; atom < molecule.getAtomCount(); atom++)
            if(molecule.getAtomStereo(atom) == Molecule.TetrahedralStereo.CLOCKWISE
                    || molecule.getAtomStereo(atom) == Molecule.TetrahedralStereo.ANTI_CLOCKWISE)
                atoms++;

        for(int bond = 0; bond < molecule.getBondCount(); bond++)
            if(molecule.getBondStereo(bond) == Molecule.BondStereo.OPPOSITE
                    || molecule.getBondStereo(bond) == Molecule.BondStereo.TOGETHER)
                bonds++;

        int[] marks = new int[2 + 2 * MARK_COUNTS.length];
        int size = 0;

        marks[size++] = MARK;

        if(query)
            marks[size++] = MARK | MARK_QUERY_BONDS;

        for(int count : MARK_COUNTS)
        {
            if(atoms >= count)
                marks[size++] = MARK | MARK_ATOMS | count;

            if(bonds >= count)
                marks[size++] = MARK | MARK_BONDS | count;
        }

        return Arrays.copyOf(marks, size);
    }


    /* whether a term of the field is a mark of a molecule, and no kind of an atom */
    public static boolean isMark(int term)
    {
        return (term & MARK) != 0;
    }


    /* the mark that every molecule that has its marks has */
    public static int getMark()
    {
        return MARK;
    }


    /* the mark of a molecule that has a query bond */
    public static int getQueryBondMark()
    {
        return MARK | MARK_QUERY_BONDS;
    }


    /* the mark that a molecule with so many atoms with a configuration has: of the greatest marked number of them */
    public static int getStereoAtomMark(int count)
    {
        return MARK | MARK_ATOMS | getMarkedCount(count);
    }


    /* the mark that a molecule with so many bonds with a configuration has */
    public static int getStereoBondMark(int count)
    {
        return MARK | MARK_BONDS | getMarkedCount(count);
    }


    private static int getMarkedCount(int count)
    {
        int marked = MARK_COUNTS[0];

        for(int value : MARK_COUNTS)
            if(value <= count)
                marked = value;

        return marked;
    }


    /* whether a kind says only the element of its atoms */
    public static boolean isUnknown(int kind)
    {
        return (kind & UNKNOWN) != 0;
    }


    /* what a kind says of its atoms; of a kind that says only the element, nothing else is known */
    public static void read(int kind, SmartsQuery.Facts facts)
    {
        facts.element = kind & 0x7f;

        if(isUnknown(kind))
        {
            facts.aromatic = false;
            facts.ring = -1;
            facts.hydrogens = -1;
            facts.degree = -1;
            facts.charged = false;
            return;
        }

        facts.aromatic = (kind & AROMATIC) != 0;
        facts.ring = (kind & RING) != 0 ? 1 : 0;
        facts.hydrogens = kind >> HYDROGENS & 0xf;
        facts.degree = kind >> DEGREE & 0xf;
        facts.charged = true;
        facts.charge = (kind >> CHARGE & 0xf) - 8;
    }
}
