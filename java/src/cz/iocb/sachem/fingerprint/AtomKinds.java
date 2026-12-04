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
 */
public class AtomKinds
{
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
