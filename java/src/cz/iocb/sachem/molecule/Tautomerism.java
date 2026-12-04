package cz.iocb.sachem.molecule;

import java.io.ByteArrayOutputStream;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IBond.Order;



/*
 * The tautomers of a molecule as one molecule, so that a search of it stands for the searches of them all.
 *
 * The tautomers that the tautomer generator makes differ in the bonds that InChI takes for alternating and that are
 * reachable from the atoms of its tautomeric groups (the bonds of the tautomerism, with their atoms), in the numbers
 * of the mobile hydrogens of the atoms of the groups, and in the negative charges that move with the hydrogens. They
 * are the ways to choose
 *
 * - which bonds of the tautomerism are double,
 * - how many mobile hydrogens each atom of a group has, and
 * - how many of the hydrogens of an atom are replaced by a negative charge
 *
 * such that every atom of the tautomerism has as many double bonds of the tautomerism and mobile hydrogens together as
 * it needs (an atom of no group has no mobile hydrogen), the atoms of a group have all the mobile hydrogens of the
 * group together, and all its charges.
 *
 * The molecule has the mobile hydrogens taken away and the charges that move with them neutralized. Its bonds of the
 * tautomerism that are not aromatic are marked: such a bond is single in some tautomers and double in others, whereas
 * an aromatic one is aromatic in all of them, whatever its order.
 *
 * The tautomers so differ, as molecules to be searched, in the orders of the marked bonds, of which every tautomer has
 * a pattern. When the patterns are few, they are found, and a bond then has the patterns in which it is double as the
 * bits of a number.
 */
public final class Tautomerism
{
    /* the most patterns of the orders of the bonds that are found, as many as a number has bits */
    public static final int PATTERN_LIMIT = 64;

    /* the search for the patterns is given up after so many steps */
    private static final int STEP_LIMIT = 100000;


    public final IAtomContainer molecule;

    /* the atoms of the tautomerism, the numbers of the double bonds and mobile hydrogens they need, and their groups */
    private final int[] atoms;
    private final int[] needs;
    private final int[] groups;

    /* the bonds of the tautomerism, as pairs of their atoms, and whether they are aromatic */
    private final int[] bonds;
    private final boolean[] aromatic;

    /* the numbers of the mobile hydrogens and of the charges of the groups */
    private final int[] groupMobiles;
    private final int[] groupCharges;

    /* by the atoms of the molecule */
    private final int[] atomNeeds;
    private final int[] atomMobiles;
    private final int[] atomBonds;
    private final int[] atomGroups;

    /*
     * The patterns of the orders of the bonds that are not aromatic: their number, or -1 when they were not found for
     * being too many, and for every bond the patterns in which it is double.
     */
    private final long[] patterns;
    private int patternCount = 0;

    /* the pattern that the molecule had when its tautomerism was described: that of the tautomer that was given */
    private int givenPattern = 0;

    /* what the search for the patterns works with */
    private int[] rests;
    private int[] opens;
    private boolean[] doubles;
    private int steps;


    Tautomerism(IAtomContainer molecule, int[] atoms, int[] needs, int[] groups, int[] bonds, boolean[] aromatic,
            int[] groupMobiles, int[] groupCharges)
    {
        this.molecule = molecule;
        this.atoms = atoms;
        this.needs = needs;
        this.groups = groups;
        this.bonds = bonds;
        this.aromatic = aromatic;
        this.groupMobiles = groupMobiles;
        this.groupCharges = groupCharges;

        this.atomNeeds = new int[molecule.getAtomCount()];
        this.atomMobiles = new int[molecule.getAtomCount()];
        this.atomBonds = new int[molecule.getAtomCount()];

        this.atomGroups = new int[molecule.getAtomCount()];
        this.patterns = new long[aromatic.length];

        for(int i = 0; i < atomGroups.length; i++)
            atomGroups[i] = -1;

        for(int i = 0; i < atoms.length; i++)
        {
            atomNeeds[atoms[i]] = needs[i];
            atomMobiles[atoms[i]] = groups[i] >= 0 ? Math.min(needs[i], groupMobiles[groups[i]]) : 0;
            atomGroups[atoms[i]] = groups[i];
        }

        for(int i = 0; i < bonds.length; i++)
            atomBonds[bonds[i]]++;

        findPatterns();
    }


    /*
     * Finds the patterns of the orders of the bonds that are not aromatic which the tautomers have: the orders are
     * chosen bond by bond, so that no atom gets more double bonds than it needs and every atom can still get what
     * it needs by its other bonds and its most mobile hydrogens, and a choice of all of them is a pattern when the
     * orders of the aromatic bonds can be chosen so too, with the groups having their mobile hydrogens then.
     */
    private void findPatterns()
    {
        rests = atomNeeds.clone();
        opens = atomBonds.clone();
        doubles = new boolean[aromatic.length];
        steps = 0;

        boolean possible = true;

        for(int atom : atoms)
            if(rests[atom] > opens[atom] + atomMobiles[atom])
                possible = false;

        if(possible && !findPatterns(0))
        {
            patternCount = -1;

            for(int i = 0; i < patterns.length; i++)
                patterns[i] = 0;
        }

        rests = null;
        opens = null;
        doubles = null;

        for(int pattern = 0; pattern < patternCount; pattern++)
            if(isGivenPattern(pattern))
                givenPattern = pattern;
    }


    /* tells whether a pattern has the orders that the bonds of the molecule have */
    private boolean isGivenPattern(int pattern)
    {
        for(int i = 0; i < aromatic.length; i++)
        {
            if(aromatic[i])
                continue;

            IBond bond = molecule.getBond(molecule.getAtom(bonds[2 * i]), molecule.getAtom(bonds[2 * i + 1]));

            if((bond.getOrder() == Order.DOUBLE) != ((patterns[i] >>> pattern & 1) != 0))
                return false;
        }

        return true;
    }


    /*
     * Chooses the orders of the bonds that are not aromatic from the given one on, and adds every choice of all of
     * them that is a pattern to the patterns. Returns false when the search is given up.
     */
    private boolean findPatterns(int bond)
    {
        if(++steps > STEP_LIMIT)
            return false;

        while(bond < aromatic.length && aromatic[bond])
            bond++;

        if(bond == aromatic.length)
        {
            if(!canChooseAromaticBonds(0))
                return steps <= STEP_LIMIT;

            if(patternCount == PATTERN_LIMIT)
                return false;

            for(int i = 0; i < aromatic.length; i++)
                if(doubles[i])
                    patterns[i] |= 1L << patternCount;

            patternCount++;
            return true;
        }

        int atom0 = bonds[2 * bond];
        int atom1 = bonds[2 * bond + 1];
        boolean going = true;

        opens[atom0]--;
        opens[atom1]--;

        /* as a double bond */
        if(rests[atom0] > 0 && rests[atom1] > 0)
        {
            rests[atom0]--;
            rests[atom1]--;
            doubles[bond] = true;

            going = findPatterns(bond + 1);

            doubles[bond] = false;
            rests[atom0]++;
            rests[atom1]++;
        }

        /* as a single bond */
        if(going && rests[atom0] <= opens[atom0] + atomMobiles[atom0]
                && rests[atom1] <= opens[atom1] + atomMobiles[atom1])
            going = findPatterns(bond + 1);

        opens[atom0]++;
        opens[atom1]++;

        return going;
    }


    /*
     * Tells whether the orders of the aromatic bonds from the given one on can be chosen so that every atom gets what
     * it needs and the groups have their mobile hydrogens, which are what the atoms need besides their double bonds.
     */
    private boolean canChooseAromaticBonds(int bond)
    {
        if(++steps > STEP_LIMIT)
            return false;

        while(bond < aromatic.length && !aromatic[bond])
            bond++;

        if(bond == aromatic.length)
        {
            int[] sums = new int[groupMobiles.length];

            for(int atom : atoms)
                if(atomGroups[atom] >= 0)
                    sums[atomGroups[atom]] += rests[atom];

            for(int group = 0; group < sums.length; group++)
                if(sums[group] != groupMobiles[group])
                    return false;

            return true;
        }

        int atom0 = bonds[2 * bond];
        int atom1 = bonds[2 * bond + 1];
        boolean found = false;

        opens[atom0]--;
        opens[atom1]--;

        if(rests[atom0] > 0 && rests[atom1] > 0)
        {
            rests[atom0]--;
            rests[atom1]--;

            found = canChooseAromaticBonds(bond + 1);

            rests[atom0]++;
            rests[atom1]++;
        }

        if(!found && rests[atom0] <= opens[atom0] + atomMobiles[atom0]
                && rests[atom1] <= opens[atom1] + atomMobiles[atom1])
            found = canChooseAromaticBonds(bond + 1);

        opens[atom0]++;
        opens[atom1]++;

        return found;
    }


    /* the number of the patterns of the orders of the bonds that are not aromatic, or -1 when they are not known */
    public int getPatternCount()
    {
        return patternCount;
    }


    /* the patterns in which a bond is double, as the bits of a number */
    public long getBondPatterns(int bond)
    {
        return patterns[bond];
    }


    /* the number of the bonds of the tautomerism, the aromatic ones included */
    public int getBondCount()
    {
        return aromatic.length;
    }


    public int getBondAtom(int bond, int end)
    {
        return bonds[2 * bond + end];
    }


    public boolean isBondAromatic(int bond)
    {
        return aromatic[bond];
    }


    /* how many double bonds of the tautomerism and mobile hydrogens an atom has together in every tautomer */
    public int getAtomNeed(int atom)
    {
        return atomNeeds[atom];
    }


    /* the most mobile hydrogens that an atom can have */
    public int getAtomMobileLimit(int atom)
    {
        return atomMobiles[atom];
    }


    /* the number of the bonds of the tautomerism that an atom has */
    public int getAtomBondCount(int atom)
    {
        return atomBonds[atom];
    }


    /*
     * Tells whether no way of having the mobile hydrogens can have the charges of the groups, so that the molecule has
     * no tautomer at all.
     */
    public boolean isEmpty()
    {
        if(patternCount == 0)
            return true;

        for(int group = 0; group < groupMobiles.length; group++)
            if(groupCharges[group] > groupMobiles[group])
                return true;

        return false;
    }


    /*
     * Tells whether no charge moves with the mobile hydrogens, so that every atom has the charge that it has in the
     * molecule in all the tautomers.
     */
    private boolean hasFixedCharges()
    {
        for(int group = 0; group < groupCharges.length; group++)
            if(groupCharges[group] != 0)
                return false;

        return true;
    }


    private static void write(ByteArrayOutputStream stream, int value) throws CDKException
    {
        if(value < 0 || value > 0xFFFF)
            throw new CDKException("molecule is too big");

        stream.write(value >> 8);
        stream.write(value & 0xFF);
    }


    /*
     * The tautomerism as the native matcher reads it: the numbers of the atoms, the bonds, the groups and the patterns
     * (zero when they are not known), whether the charges are fixed, and the pattern that the molecule was given
     * with, which the matcher tries first; then the atoms (the atom, its need, its group increased by one), the bonds
     * (their atoms, whether they are aromatic, and their patterns in four parts from the lowest one) and the groups
     * (their mobile hydrogens and charges), every number in two bytes.
     */
    public byte[] asBytes() throws CDKException
    {
        ByteArrayOutputStream stream = new ByteArrayOutputStream();

        write(stream, atoms.length);
        write(stream, aromatic.length);
        write(stream, groupMobiles.length);
        write(stream, Math.max(patternCount, 0));
        write(stream, hasFixedCharges() ? 1 : 0);
        write(stream, givenPattern);

        for(int i = 0; i < atoms.length; i++)
        {
            write(stream, atoms[i]);
            write(stream, needs[i]);
            write(stream, groups[i] + 1);
        }

        for(int i = 0; i < aromatic.length; i++)
        {
            write(stream, bonds[2 * i]);
            write(stream, bonds[2 * i + 1]);
            write(stream, aromatic[i] ? 1 : 0);

            for(int part = 0; part < 4; part++)
                write(stream, (int) (patterns[i] >>> 16 * part & 0xFFFF));
        }

        for(int i = 0; i < groupMobiles.length; i++)
        {
            write(stream, groupMobiles[i]);
            write(stream, groupCharges[i]);
        }

        return stream.toByteArray();
    }
}
