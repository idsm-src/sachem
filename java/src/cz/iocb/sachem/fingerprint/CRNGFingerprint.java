package cz.iocb.sachem.fingerprint;

import java.io.IOException;
import java.io.ObjectInputStream;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import cz.iocb.sachem.molecule.BinaryMolecule;
import cz.iocb.sachem.molecule.Isomorphism;
import cz.iocb.sachem.molecule.Molecule;
import cz.iocb.sachem.molecule.Molecule.BondType;



/*
 * The fingerprint of the rings of a molecule: the ring patterns that the molecule holds, each with the number of the
 * ways in which it is held.
 *
 * A molecule holds a few of the hundreds of the patterns, and matching a pattern that it does not hold costs a walk
 * over its atoms. So the atoms and the bonds that a pattern needs are counted first: a pattern is matched only with a
 * molecule that has enough atoms of each of its elements and enough bonds of each of its kinds, where a bond of a
 * pattern that lies on a cycle needs a bond of the molecule that lies on a cycle as well.
 */
public class CRNGFingerprint extends Fingerprint
{
    /* the bit of the key of a kind of bonds that marks the bonds lying on a cycle */
    private static final int CYCLE = 1 << 24;

    private static final Isomorphism[] patterns;

    /*
     * What the patterns need. The elements of their atoms and the kinds of their bonds (the type of a bond with the
     * elements of its atoms, and whether it lies on a cycle) are numbered, and a pattern has the pairs of such a number
     * and of how many atoms or bonds of it the pattern has. A pattern that takes other atoms or bonds for its own than
     * those of the same element and type has no pairs, so it is always matched.
     */
    private static final int[][] needs;
    private static final int needCount;

    /* the numbers of the elements, by their atomic numbers, and of the kinds of the bonds, in a hash table of their keys */
    private static final int[] elementNeeds = new int[256];
    private static final int[] bondKeys;
    private static final int[] bondNeeds;


    static
    {
        try(ObjectInputStream in = new ObjectInputStream(CRNGFingerprint.class.getResourceAsStream("/patterns.bin")))
        {
            byte[][] molecules = (byte[][]) in.readObject();
            patterns = new Isomorphism[molecules.length];
            needs = new int[molecules.length][];

            Map<Integer, Integer> elements = new HashMap<Integer, Integer>();
            Map<Integer, Integer> bonds = new HashMap<Integer, Integer>();
            int count = 0;

            for(int i = 0; i < molecules.length; i++)
            {
                BinaryMolecule pattern = new BinaryMolecule(molecules[i]);
                patterns[i] = new Isomorphism(pattern);

                Map<Integer, Integer> counts = new HashMap<Integer, Integer>();
                boolean[] bridges = findBridges(pattern);
                boolean plain = true;

                for(int atom = 0; atom < pattern.getAtomCount(); atom++)
                {
                    /* an atom that is no element matches other atoms than those of its own number */
                    if(pattern.getAtomNumber(atom) <= 0)
                        plain = false;

                    Integer need = elements.get(pattern.getAtomNumber(atom) & 0xff);

                    if(need == null)
                        elements.put(pattern.getAtomNumber(atom) & 0xff, need = count++);

                    counts.merge(need, 1, Integer::sum);

                    for(int other : pattern.getBondedAtoms(atom))
                    {
                        if(other < atom)
                            continue;

                        int bond = pattern.getBond(atom, other);
                        byte type = pattern.getBondType(bond);

                        /* a query bond matches bonds of other types than its own */
                        if(type == BondType.SINGLE_OR_DOUBLE || type == BondType.SINGLE_OR_AROMATIC
                                || type == BondType.DOUBLE_OR_AROMATIC || type == BondType.ANY)
                            plain = false;

                        int key = getBondKey(pattern, atom, other) | (bridges[bond] ? 0 : CYCLE);
                        need = bonds.get(key);

                        if(need == null)
                            bonds.put(key, need = count++);

                        counts.merge(need, 1, Integer::sum);
                    }
                }

                needs[i] = new int[plain ? 2 * counts.size() : 0];

                if(plain)
                {
                    int position = 0;

                    for(Map.Entry<Integer, Integer> entry : counts.entrySet())
                    {
                        needs[i][position++] = entry.getKey();
                        needs[i][position++] = entry.getValue();
                    }
                }
            }

            needCount = count;

            Arrays.fill(elementNeeds, -1);

            for(Map.Entry<Integer, Integer> entry : elements.entrySet())
                elementNeeds[entry.getKey()] = entry.getValue();

            /* the table is at most a quarter full */
            int size = Integer.highestOneBit(Math.max(4 * bonds.size(), 1)) * 2;

            bondKeys = new int[size];
            bondNeeds = new int[size];

            Arrays.fill(bondNeeds, -1);

            for(Map.Entry<Integer, Integer> entry : bonds.entrySet())
            {
                int slot = getSlot(entry.getKey(), size - 1);

                while(bondNeeds[slot] != -1)
                    slot = (slot + 1) & (size - 1);

                bondKeys[slot] = entry.getKey();
                bondNeeds[slot] = entry.getValue();
            }
        }
        catch(IOException | ClassNotFoundException e)
        {
            throw new RuntimeException(e);
        }
    }


    /* the key of the kind of a bond: its type with the elements of its atoms, whichever of them is the first */
    private static int getBondKey(Molecule molecule, int atom, int other)
    {
        int number0 = molecule.getAtomNumber(atom) & 0xff;
        int number1 = molecule.getAtomNumber(other) & 0xff;

        return molecule.getBondType(molecule.getBond(atom, other)) << 16 | Math.min(number0, number1) << 8
                | Math.max(number0, number1);
    }


    private static int getSlot(int key, int mask)
    {
        return (key * 0x9E3779B9 >>> 12) & mask;
    }


    /* counts a bond of the molecule if any pattern needs bonds of its kind */
    private static void countBond(int[] counts, int key)
    {
        int mask = bondKeys.length - 1;
        int slot = getSlot(key, mask);

        while(bondNeeds[slot] != -1 && bondKeys[slot] != key)
            slot = (slot + 1) & mask;

        if(bondNeeds[slot] != -1)
            counts[bondNeeds[slot]]++;
    }


    /*
     * Finds the bonds of a molecule that lie on no cycle (its bridges). The atoms are walked through by their bonds,
     * each atom from the one that the walk has met it from, and numbered as they are met. A bond that the walk has
     * gone by is a bridge when no atom met behind it is bonded to an atom met before it.
     */
    private static boolean[] findBridges(Molecule molecule)
    {
        int count = molecule.getAtomCount();
        boolean[] bridges = new boolean[molecule.getBondCount()];

        int[] numbers = new int[count];     /* the atoms as they were met, zero for an atom that was not */
        int[] reached = new int[count];     /* the least number that an atom, or an atom met behind it, is bonded to */
        int[] entries = new int[count];     /* the bonds by which the walk has come to the atoms */
        int[] path = new int[count];        /* the atoms from the start of the walk to its current atom */
        int[] tried = new int[count];       /* how many neighbours of each of them were tried */
        int met = 0;

        for(int start = 0; start < count; start++)
        {
            if(numbers[start] != 0)
                continue;

            int depth = 0;

            path[0] = start;
            tried[0] = 0;
            entries[start] = -1;
            numbers[start] = reached[start] = ++met;

            while(depth >= 0)
            {
                int atom = path[depth];
                int[] neighbors = molecule.getBondedAtoms(atom);

                if(tried[depth] < neighbors.length)
                {
                    int other = neighbors[tried[depth]++];
                    int bond = molecule.getBond(atom, other);

                    if(bond == entries[atom])
                        continue;

                    if(numbers[other] == 0)
                    {
                        entries[other] = bond;
                        numbers[other] = reached[other] = ++met;

                        path[++depth] = other;
                        tried[depth] = 0;
                    }
                    else if(numbers[other] < reached[atom])
                    {
                        reached[atom] = numbers[other];
                    }
                }
                else if(--depth >= 0)
                {
                    int previous = path[depth];

                    if(reached[atom] < reached[previous])
                        reached[previous] = reached[atom];

                    if(reached[atom] > numbers[previous])
                        bridges[entries[atom]] = true;
                }
            }
        }

        return bridges;
    }


    public static final Map<Integer, Integer> getFingerprint(Molecule molecule, Map<Integer, Set<Integer>> info)
    {
        Map<Integer, Integer> fp = new HashMap<Integer, Integer>();

        boolean[] bridges = findBridges(molecule);
        int[] counts = new int[needCount];

        for(int atom = 0; atom < molecule.getAtomCount(); atom++)
        {
            int need = elementNeeds[molecule.getAtomNumber(atom) & 0xff];

            if(need != -1)
                counts[need]++;

            for(int other : molecule.getBondedAtoms(atom))
            {
                if(other < atom)
                    continue;

                int key = getBondKey(molecule, atom, other);

                /* a bond on a cycle serves the bonds of the patterns that lie on none as well */
                countBond(counts, key);

                if(!bridges[molecule.getBond(atom, other)])
                    countBond(counts, key | CYCLE);
            }
        }


        patterns:
        for(int i = 0; i < patterns.length; i++)
        {
            for(int j = 0; j < needs[i].length; j += 2)
                if(counts[needs[i][j]] < needs[i][j + 1])
                    continue patterns;

            List<int[]> matches = patterns[i].matchAll(molecule, 256);

            if(matches.size() == 0)
                continue;

            setFp(fp, i, matches.size());

            if(info != null)
            {
                for(int[] match : matches)
                    for(int atom : match)
                        setInfo(info, i, atom);
            }
        }

        return fp;
    }
}
