package cz.iocb.sachem.molecule;

import java.io.ByteArrayOutputStream;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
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
 * a pattern. The tautomerism falls into parts that do not depend on each other: the atoms that no bond of the
 * tautomerism and no group joins are in different parts, and what a tautomer has in one part can be had with whatever
 * a tautomer has in another one (the amide groups of a peptide are such parts). So the patterns are found part by
 * part: when a part has few patterns of the orders of its marked bonds, they are found, and a bond then has the
 * patterns of its part in which it is double as the bits of a number. The patterns of the whole are the choices of a
 * pattern for every part, which may be too many to be found one by one.
 */
public final class Tautomerism
{
    /* the most patterns of the orders of the bonds of a part that are found, as many as a number has bits */
    public static final int PATTERN_LIMIT = 64;

    /* the search for the patterns of a part is given up after so many steps */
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

    /*
     * The numbers of the written hydrogens of the groups: the hydrogens of the heteroatoms of a group that a query has
     * written as atoms and that move with the others, between the heteroatoms of the group (see
     * holdsWrittenHydrogens). The molecule is without them, as it is without the mobile hydrogens; a search for its
     * substructure then asks the heteroatoms of the group to have so many hydrogens in a tautomer together that the
     * atoms that they are matched with have as well.
     */
    private final int[] groupWritten;

    /* by the atoms of the molecule */
    private final int[] atomNeeds;
    private final int[] atomMobiles;
    private final int[] atomBonds;
    private final int[] atomGroups;

    /* the parts of the tautomerism: their number, and the part of an atom of the molecule (-1 outside) and of a bond */
    private final int partCount;
    private final int[] atomParts;
    private final int[] bondParts;

    /*
     * The patterns of the orders of the bonds of a part that are not aromatic: their number by the parts, or -1 when
     * they were not found for being too many, and for every bond the patterns of its part in which it is double.
     */
    private final long[] patterns;
    private final int[] patternCounts;

    /* the patterns that the parts had when the tautomerism was described: those of the tautomer that was given */
    private final int[] givenPatterns;

    /* what the search for the patterns works with */
    private int[] rests;
    private int[] opens;
    private boolean[] doubles;
    private int[] partBonds;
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
        this.groupWritten = new int[groupMobiles.length];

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


        /* the atoms of a bond of the tautomerism are in one part, and so are the atoms of a group */
        int[] parents = new int[molecule.getAtomCount()];
        int[] groupAtoms = new int[groupMobiles.length];

        for(int i = 0; i < parents.length; i++)
            parents[i] = i;

        for(int i = 0; i < groupAtoms.length; i++)
            groupAtoms[i] = -1;

        for(int i = 0; i < aromatic.length; i++)
            parents[find(parents, bonds[2 * i])] = find(parents, bonds[2 * i + 1]);

        for(int i = 0; i < atoms.length; i++)
        {
            if(groups[i] < 0)
                continue;

            if(groupAtoms[groups[i]] >= 0)
                parents[find(parents, atoms[i])] = find(parents, groupAtoms[groups[i]]);

            groupAtoms[groups[i]] = atoms[i];
        }

        this.atomParts = new int[molecule.getAtomCount()];
        this.bondParts = new int[aromatic.length];

        for(int i = 0; i < atomParts.length; i++)
            atomParts[i] = -1;

        int count = 0;

        for(int atom : atoms)
        {
            int root = find(parents, atom);

            if(atomParts[root] < 0)
                atomParts[root] = count++;

            atomParts[atom] = atomParts[root];
        }

        for(int i = 0; i < aromatic.length; i++)
            bondParts[i] = atomParts[bonds[2 * i]];

        this.partCount = count;
        this.patternCounts = new int[count];
        this.givenPatterns = new int[count];

        for(int part = 0; part < count; part++)
            findPatterns(part);
    }


    private static int find(int[] parents, int item)
    {
        while(parents[item] != item)
            item = parents[item] = parents[parents[item]];

        return item;
    }


    /*
     * Finds the patterns of the orders of the bonds of a part that are not aromatic which the tautomers have: the
     * orders are chosen bond by bond, so that no atom gets more double bonds than it needs and every atom can still
     * get what it needs by its other bonds and its most mobile hydrogens, and a choice of all of them is a pattern
     * when the orders of the aromatic bonds of the part can be chosen so too, with the groups of the part having
     * their mobile hydrogens then.
     */
    private void findPatterns(int part)
    {
        int count = 0;

        for(int i = 0; i < aromatic.length; i++)
            if(bondParts[i] == part)
                count++;

        partBonds = new int[count];
        count = 0;

        /* the bonds whose orders are chosen come first, then those whose orders are only looked for */
        for(int pass = 0; pass < 2; pass++)
            for(int i = 0; i < aromatic.length; i++)
                if(bondParts[i] == part && aromatic[i] == (pass == 1))
                    partBonds[count++] = i;

        rests = atomNeeds.clone();
        opens = atomBonds.clone();
        doubles = new boolean[aromatic.length];
        steps = 0;

        boolean possible = true;

        for(int atom : atoms)
            if(atomParts[atom] == part && rests[atom] > opens[atom] + atomMobiles[atom])
                possible = false;

        if(possible && !findPatterns(part, 0))
        {
            patternCounts[part] = -1;

            for(int bond : partBonds)
                patterns[bond] = 0;
        }

        rests = null;
        opens = null;
        doubles = null;
        partBonds = null;

        for(int pattern = 0; pattern < patternCounts[part]; pattern++)
            if(isGivenPattern(part, pattern))
                givenPatterns[part] = pattern;
    }


    /* tells whether a pattern of a part has the orders that the bonds of the molecule have */
    private boolean isGivenPattern(int part, int pattern)
    {
        for(int i = 0; i < aromatic.length; i++)
        {
            if(aromatic[i] || bondParts[i] != part)
                continue;

            IBond bond = molecule.getBond(molecule.getAtom(bonds[2 * i]), molecule.getAtom(bonds[2 * i + 1]));

            if((bond.getOrder() == Order.DOUBLE) != ((patterns[i] >>> pattern & 1) != 0))
                return false;
        }

        return true;
    }


    /*
     * Chooses the orders of the bonds of a part that are not aromatic from the given one of them on, and adds every
     * choice of all of them that is a pattern to the patterns of the part. Returns false when the search is given
     * up.
     */
    private boolean findPatterns(int part, int position)
    {
        if(++steps > STEP_LIMIT)
            return false;

        if(position == partBonds.length || aromatic[partBonds[position]])
        {
            if(!canChooseAromaticBonds(part, position))
                return steps <= STEP_LIMIT;

            if(patternCounts[part] == PATTERN_LIMIT)
                return false;

            for(int bond : partBonds)
                if(doubles[bond])
                    patterns[bond] |= 1L << patternCounts[part];

            patternCounts[part]++;
            return true;
        }

        int bond = partBonds[position];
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

            going = findPatterns(part, position + 1);

            doubles[bond] = false;
            rests[atom0]++;
            rests[atom1]++;
        }

        /* as a single bond */
        if(going && rests[atom0] <= opens[atom0] + atomMobiles[atom0]
                && rests[atom1] <= opens[atom1] + atomMobiles[atom1])
            going = findPatterns(part, position + 1);

        opens[atom0]++;
        opens[atom1]++;

        return going;
    }


    /*
     * Tells whether the orders of the aromatic bonds of a part from the given one of its bonds on can be chosen so
     * that every atom gets what it needs and the groups of the part have their mobile hydrogens, which are what the
     * atoms need besides their double bonds.
     */
    private boolean canChooseAromaticBonds(int part, int position)
    {
        if(++steps > STEP_LIMIT)
            return false;

        if(position == partBonds.length)
        {
            int[] sums = new int[groupMobiles.length];
            boolean[] own = new boolean[groupMobiles.length];

            for(int atom : atoms)
            {
                if(atomParts[atom] == part && atomGroups[atom] >= 0)
                {
                    sums[atomGroups[atom]] += rests[atom];
                    own[atomGroups[atom]] = true;
                }
            }

            for(int group = 0; group < sums.length; group++)
                if(own[group] && sums[group] != groupMobiles[group])
                    return false;

            return true;
        }

        int bond = partBonds[position];
        int atom0 = bonds[2 * bond];
        int atom1 = bonds[2 * bond + 1];
        boolean found = false;

        opens[atom0]--;
        opens[atom1]--;

        if(rests[atom0] > 0 && rests[atom1] > 0)
        {
            rests[atom0]--;
            rests[atom1]--;

            found = canChooseAromaticBonds(part, position + 1);

            rests[atom0]++;
            rests[atom1]++;
        }

        if(!found && rests[atom0] <= opens[atom0] + atomMobiles[atom0]
                && rests[atom1] <= opens[atom1] + atomMobiles[atom1])
            found = canChooseAromaticBonds(part, position + 1);

        opens[atom0]++;
        opens[atom1]++;

        return found;
    }


    /* says how many of the hydrogens of the atoms of a group, by the order of the groups, are written hydrogens */
    public void setWrittenHydrogens(int group, int count)
    {
        groupWritten[group] = count;
    }


    /*
     * Tells whether an atom of a tautomeric group may have the written hydrogens of its group: whether it is a
     * heteroatom. A carbon atom comes into a group by a proton shift to a carbon (the keto-enol tautomerism) and has
     * hydrogens of its own in every tautomer, so a written hydrogen let move onto it would ask nothing of a molecule:
     * a hydrogen written on a nitrogen of an amide would be satisfied by the hydrogens of the carbon next to the
     * carbonyl. So the written hydrogens move between the heteroatoms of their group, and one written on a carbon
     * atom stays where it is written.
     */
    public static boolean holdsWrittenHydrogens(IAtom atom)
    {
        Integer number = atom.getAtomicNumber();

        return number != null && number != 6;
    }


    /* the number of the parts of the tautomerism that do not depend on each other */
    public int getPartCount()
    {
        return partCount;
    }


    /*
     * The number of the patterns of the orders of the bonds of a part that are not aromatic, or -1 when they are not
     * known.
     */
    public int getPatternCount(int part)
    {
        return patternCounts[part];
    }


    /* the part of a bond */
    public int getBondPart(int bond)
    {
        return bondParts[bond];
    }


    /* the patterns of the part of a bond in which the bond is double, as the bits of a number */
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
        for(int part = 0; part < partCount; part++)
            if(patternCounts[part] == 0)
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


    /* the hydrogens that an atom has in every tautomer: those that are not written as atoms and are not mobile */
    private int getFixedHydrogens(int atom)
    {
        Integer hydrogens = molecule.getAtom(atom).getImplicitHydrogenCount();

        return hydrogens != null ? hydrogens : 0;
    }


    private static void write(ByteArrayOutputStream stream, int value) throws CDKException
    {
        if(value < 0 || value > 0xFFFF)
            throw new CDKException("molecule is too big");

        stream.write(value >> 8);
        stream.write(value & 0xFF);
    }


    /*
     * The tautomerism as the native matcher reads it: the numbers of the atoms, the bonds, the groups and the parts,
     * and whether the charges are fixed; then the atoms (the atom, its need, its group increased by one, its part,
     * the hydrogens that it has in every tautomer, which are those that the molecule has left it, and whether it may
     * have the written hydrogens of its group),
     * the bonds (their atoms, whether they are aromatic, and their patterns in four pieces from the lowest one), the
     * groups (their mobile hydrogens, charges and written hydrogens) and the parts (the number of their patterns,
     * zero when they are not known, and the pattern that the molecule was given with, which the matcher tries
     * first), every number in two bytes.
     */
    public byte[] asBytes() throws CDKException
    {
        ByteArrayOutputStream stream = new ByteArrayOutputStream();

        write(stream, atoms.length);
        write(stream, aromatic.length);
        write(stream, groupMobiles.length);
        write(stream, partCount);
        write(stream, hasFixedCharges() ? 1 : 0);

        for(int i = 0; i < atoms.length; i++)
        {
            write(stream, atoms[i]);
            write(stream, needs[i]);
            write(stream, groups[i] + 1);
            write(stream, atomParts[atoms[i]]);
            write(stream, getFixedHydrogens(atoms[i]));
            write(stream, holdsWrittenHydrogens(molecule.getAtom(atoms[i])) ? 1 : 0);
        }

        for(int i = 0; i < aromatic.length; i++)
        {
            write(stream, bonds[2 * i]);
            write(stream, bonds[2 * i + 1]);
            write(stream, aromatic[i] ? 1 : 0);

            for(int piece = 0; piece < 4; piece++)
                write(stream, (int) (patterns[i] >>> 16 * piece & 0xFFFF));
        }

        for(int i = 0; i < groupMobiles.length; i++)
        {
            write(stream, groupMobiles[i]);
            write(stream, groupCharges[i]);
            write(stream, groupWritten[i]);
        }

        for(int part = 0; part < partCount; part++)
        {
            write(stream, Math.max(patternCounts[part], 0));
            write(stream, givenPatterns[part]);
        }

        return stream.toByteArray();
    }
}
