/*
 * Copyright (C) 2003-2009 Greg Landrum and Rational Discovery LLC
 * Copyright (C) 2016-2017 Miroslav Kratochvil
 * Copyright (C) 2016-2019 Jakub Galgonek
 *
 * Subgraph functions of this file are part of the RDKit.
 *
 * The contents are covered by the terms of the BSD license which is included in the file license.txt, found at the root
 * of the RDKit source tree.
 */
package cz.iocb.sachem.fingerprint;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import cz.iocb.sachem.molecule.Molecule;
import cz.iocb.sachem.molecule.Molecule.BondType;
import cz.iocb.sachem.molecule.Tautomerism;



/*
 * The fingerprint of the subgraphs of a molecule: the connected sets of its bonds up to a given size, each hashed by
 * its shape with the kinds of its atoms and bonds, and counted.
 *
 * A molecule has thousands of such subgraphs, and the fingerprint is most of what indexing a molecule costs, so the
 * subgraphs are neither kept nor described by collections: they are hashed as they are found, in arrays that the
 * fingerprint of a molecule allocates once.
 */
public class SGFingerprint extends Fingerprint
{
    /* what a subgraph that is not hashed has for its hash: one that is neither a tree nor a cycle with trees */
    private static final long NONE = Long.MIN_VALUE;

    /* the hash of the two atoms that are left of a tree whose centre is a bond */
    private static final int PAIR = 666;

    /* a subgraph that has more different hashes among the tautomers of its molecule than this is not used */
    private static final int ALTERNATIVE_LIMIT = 16;

    /*
     * A subgraph of the skeleton of a pattern may have more hashes: its bonds between aromatic atoms are mostly
     * either single or aromatic, so a subgraph of an aromatic ring has many, and those of a few hashes say little.
     * A subgraph whose atoms and bonds can be chosen in more ways than the second limit is not hashed at all.
     */
    private static final int SKELETON_ALTERNATIVE_LIMIT = 64;
    private static final int CHOICE_LIMIT = 1024;


    /*
     * The bonds and the atoms of a molecule that are not the same in all the molecules that the molecule stands for.
     *
     * A molecule that stands for its tautomers has bonds that are single in some of the tautomers and double in the
     * others, with what the atoms of the tautomerism need, by the atoms and the bonds of the molecule. A skeleton of a
     * pattern has bonds that can be of a few types and atoms that can be of a few elements, each whatever the others
     * are: they are given by their lists.
     */
    private static final class Variation
    {
        private final boolean[] variable;
        private final int[] needs;          /* the double bonds and the mobile hydrogens that an atom has together */
        private final int[] mobiles;        /* the most mobile hydrogens that an atom can have */
        private final int[] bonds;          /* the bonds of the tautomerism of an atom, the aromatic ones included */

        /*
         * The parts of the tautomerism that do not depend on each other, by the variable bonds, with the numbers of
         * the patterns of the orders of their bonds, when the patterns are known, and the patterns of its part in
         * which a bond is double.
         */
        private final int[] parts;
        private final int[] patternCounts;
        private final long[] patterns;

        /* the types that the variable bonds, and the elements that the variable atoms, of a skeleton can have */
        private final int[][] types;
        private final int[][] elements;


        private Variation(Molecule molecule, int[][] elements, int[][] types)
        {
            this.variable = new boolean[molecule.getBondCount()];
            this.needs = null;
            this.mobiles = null;
            this.bonds = null;
            this.parts = null;
            this.patternCounts = null;
            this.patterns = null;
            this.types = new int[molecule.getBondCount()][];
            this.elements = new int[molecule.getAtomCount()][];

            for(int atom = 0; atom < molecule.getAtomCount() && atom < elements.length; atom++)
                if(elements[atom] != null && elements[atom].length > 1)
                    this.elements[atom] = elements[atom];

            for(int bond = 0; bond < molecule.getBondCount() && bond < types.length; bond++)
            {
                if(types[bond] == null || types[bond].length < 2)
                    continue;

                boolean plain = true;

                for(int type : types[bond])
                    if(type > BondType.AROMATIC)
                        plain = false;

                /* a bond that can be a query bond of a molecule is not walked through */
                if(plain)
                {
                    this.variable[bond] = true;
                    this.types[bond] = types[bond];
                }
            }
        }


        private Variation(Molecule molecule, Tautomerism tautomerism)
        {
            variable = new boolean[molecule.getBondCount()];
            needs = new int[molecule.getAtomCount()];
            mobiles = new int[molecule.getAtomCount()];
            bonds = new int[molecule.getAtomCount()];

            /* the atoms of the tautomerism are heavy atoms, which a binary molecule has as its first ones */
            for(int atom = 0; atom < molecule.getAtomCount() && atom < tautomerism.molecule.getAtomCount(); atom++)
            {
                needs[atom] = tautomerism.getAtomNeed(atom);
                mobiles[atom] = tautomerism.getAtomMobileLimit(atom);
                bonds[atom] = tautomerism.getAtomBondCount(atom);
            }

            types = null;
            elements = null;
            parts = new int[molecule.getBondCount()];
            patternCounts = new int[tautomerism.getPartCount()];
            patterns = new long[molecule.getBondCount()];

            for(int part = 0; part < patternCounts.length; part++)
                patternCounts[part] = tautomerism.getPatternCount(part);

            for(int i = 0; i < tautomerism.getBondCount(); i++)
            {
                if(!tautomerism.isBondAromatic(i))
                {
                    int bond = molecule.getBond(tautomerism.getBondAtom(i, 0), tautomerism.getBondAtom(i, 1));

                    variable[bond] = true;
                    parts[bond] = tautomerism.getBondPart(i);
                    patterns[bond] = tautomerism.getBondPatterns(i);
                }
            }
        }


        /* tells whether the subgraphs of a molecule go through a bond: one that has a type in every tautomer */
        private static boolean isWalked(Molecule molecule, Variation variation, int bond)
        {
            return molecule.getBondType(bond) <= BondType.AROMATIC || variation != null && variation.variable[bond];
        }


        /* tells whether the subgraphs of a molecule go through an atom: an element, or an atom that is one of a few */
        private static boolean isWalkedAtom(Molecule molecule, Variation variation, int atom)
        {
            return molecule.getAtomNumber(atom) > Molecule.AtomType.H
                    || variation != null && variation.elements != null && variation.elements[atom] != null;
        }
    }


    /*
     * The subgraphs of a molecule that have different hashes in different tautomers: the hashes that a subgraph can
     * have, of which every tautomer has one, and the atoms of the subgraphs that have them.
     */
    public static final class Alternatives
    {
        public final List<int[]> hashes = new ArrayList<int[]>();
        public final List<Set<Integer>> atoms = new ArrayList<Set<Integer>>();

        private final Map<List<Integer>, Set<Integer>> map = new HashMap<List<Integer>, Set<Integer>>();


        private Set<Integer> get(int[] alternatives, int count)
        {
            List<Integer> key = new ArrayList<Integer>(count);

            for(int i = 0; i < count; i++)
                key.add(alternatives[i]);

            Set<Integer> set = map.get(key);

            if(set == null)
            {
                set = new HashSet<Integer>();
                map.put(key, set);

                hashes.add(Arrays.copyOf(alternatives, count));
                atoms.add(set);
            }

            return set;
        }
    }


    /*
     * The numbers of the subgraphs of a molecule by their hashes.
     */
    private static final class Counter
    {
        private int[] keys = new int[1024];
        private int[] counts = new int[1024];
        private int size = 0;


        private void add(int key)
        {
            int mask = keys.length - 1;
            int slot = (key * 0x9E3779B9 >>> 12) & mask;

            while(counts[slot] != 0 && keys[slot] != key)
                slot = (slot + 1) & mask;

            if(counts[slot]++ == 0)
            {
                keys[slot] = key;

                if(++size * 2 > keys.length)
                    grow();
            }
        }


        private void grow()
        {
            int[] oldKeys = keys;
            int[] oldCounts = counts;

            keys = new int[2 * oldKeys.length];
            counts = new int[2 * oldKeys.length];

            int mask = keys.length - 1;

            for(int i = 0; i < oldKeys.length; i++)
            {
                if(oldCounts[i] == 0)
                    continue;

                int slot = (oldKeys[i] * 0x9E3779B9 >>> 12) & mask;

                while(counts[slot] != 0)
                    slot = (slot + 1) & mask;

                keys[slot] = oldKeys[i];
                counts[slot] = oldCounts[i];
            }
        }


        private Map<Integer, Integer> toMap()
        {
            Map<Integer, Integer> map = new HashMap<Integer, Integer>(2 * size);

            for(int i = 0; i < keys.length; i++)
                if(counts[i] != 0)
                    map.put(keys[i], counts[i]);

            return map;
        }
    }


    /*
     * Hashes the subgraphs of a molecule.
     *
     * The subgraphs are found by adding a bond to a subgraph found before, so the hasher keeps one subgraph, to which
     * a bond is added and from which the bond added last is taken away: the subgraph is not described anew for every
     * hash, which would cost as much as hashing it.
     *
     * The hash of a subgraph does not depend on how its atoms and bonds are numbered. The leaves of the subgraph are
     * removed, layer by layer: a leaf is hashed from its atom, its bond and the hashes of the leaves that were removed
     * from it before, and the hash is given to the atom that the leaf hangs on. A tree so ends at its centre: an atom,
     * which is hashed with what it was given, or two atoms joined by a bond, which are hashed as a pair. What is left
     * otherwise has to be a single cycle, whose atoms, hashed with what they were given, and bonds are read around the
     * cycle from the atom and in the direction that give the least sequence. Any other subgraph, one of more cycles,
     * has no hash.
     */
    private static final class Hasher
    {
        private final Molecule molecule;

        /* the most neighbours that an atom of a subgraph can have, the entries of an atom in the arrays by them */
        private final int width;

        /* the atoms of the subgraph, by which the other arrays are indexed, in the order in which they came */
        private final int[] atoms;
        private int count;

        /* where the atoms of the molecule are among the atoms of the subgraph, -1 for those that are not there */
        private final int[] positions;

        /*
         * The bonds of the subgraph in the order in which they were added: their atoms, how many of them came, where
         * the atoms have the bonds among their neighbours, and the hashes that the bonds have now.
         */
        private final int[] ends;
        private final int[] brought;
        private final int[] slots;
        private final int[] types;
        private int size;

        private final int[] hashes;         /* the hashes of the atoms themselves */
        private final int[] sizes;          /* the numbers of the neighbours of the atoms in the subgraph */
        private final int[] neighbors;      /* the neighbours of an atom, from its first entry on */
        private final int[] bonds;          /* the hashes of the bonds to the neighbours */

        /*
         * The neighbours of an atom and the hashes of its bonds, each folded by the exclusive or: this is the neighbour
         * of an atom that has one, with the hash of its bond, and gives the other neighbour of an atom that has two,
         * and the hash of the bond to it, by the one that is known.
         */
        private final int[] neighborSums;
        private final int[] bondSums;

        /* what the removal of the leaves works with */
        private final int[] degrees;        /* the numbers of the neighbours that are not removed */
        private final int[] leftNeighbors;  /* the folded neighbours that are not removed, and their bonds */
        private final int[] leftBonds;
        private final int[] covers;         /* the hashes of the leaves that were removed from the atoms */
        private final int[] coverSizes;
        private final boolean[] removed;
        private final boolean[] leaf;       /* the atoms of the layer of leaves that is being removed */
        private final int[] layer;
        private final int[] coming;         /* the atoms whose last but one neighbour the layer removes */
        private final int[] cycle;          /* read round the cycle, three times in a row */
        private final int[] pair = new int[2];


        private Hasher(Molecule molecule, int maxBonds)
        {
            /* a connected subgraph has at most one atom more than it has bonds */
            int maxAtoms = maxBonds + 1;

            this.molecule = molecule;
            this.width = maxBonds;
            this.atoms = new int[maxAtoms];
            this.positions = new int[molecule.getAtomCount()];
            this.ends = new int[2 * maxBonds];
            this.brought = new int[maxBonds];
            this.slots = new int[2 * maxBonds];
            this.types = new int[maxBonds];
            this.hashes = new int[maxAtoms];
            this.sizes = new int[maxAtoms];
            this.neighbors = new int[maxAtoms * maxBonds];
            this.bonds = new int[maxAtoms * maxBonds];
            this.neighborSums = new int[maxAtoms];
            this.bondSums = new int[maxAtoms];
            this.degrees = new int[maxAtoms];
            this.leftNeighbors = new int[maxAtoms];
            this.leftBonds = new int[maxAtoms];
            this.covers = new int[maxAtoms * maxBonds];
            this.coverSizes = new int[maxAtoms];
            this.removed = new boolean[maxAtoms];
            this.leaf = new boolean[maxAtoms];
            this.layer = new int[maxAtoms];
            this.coming = new int[maxAtoms];
            this.cycle = new int[3 * 2 * maxAtoms];

            Arrays.fill(positions, -1);
        }


        /* the index of an atom in the subgraph, which the atom gets when a bond brings it */
        private int index(int atom)
        {
            int index = positions[atom];

            if(index == -1)
            {
                index = positions[atom] = count++;

                atoms[index] = atom;
                hashes[index] = hashAtom(molecule, atom);
                sizes[index] = 0;
                neighborSums[index] = 0;
                bondSums[index] = 0;
            }

            return index;
        }


        /* adds a bond of the molecule to the subgraph */
        private void push(int bond)
        {
            int before = count;
            int type = hashBond(molecule, bond);
            int a0 = index(molecule.getBondAtom(bond, 0));
            int a1 = index(molecule.getBondAtom(bond, 1));

            slots[2 * size] = sizes[a0];
            neighbors[a0 * width + sizes[a0]] = a1;
            bonds[a0 * width + sizes[a0]++] = type;

            slots[2 * size + 1] = sizes[a1];
            neighbors[a1 * width + sizes[a1]] = a0;
            bonds[a1 * width + sizes[a1]++] = type;

            neighborSums[a0] ^= a1;
            neighborSums[a1] ^= a0;
            bondSums[a0] ^= type;
            bondSums[a1] ^= type;

            ends[2 * size] = a0;
            ends[2 * size + 1] = a1;
            types[size] = type;
            brought[size++] = count - before;
        }


        /* gives another type to a bond of the subgraph, by the order in which the bonds were added */
        private void retype(int bond, int type)
        {
            int a0 = ends[2 * bond];
            int a1 = ends[2 * bond + 1];
            int change = types[bond] ^ type;

            bonds[a0 * width + slots[2 * bond]] = type;
            bonds[a1 * width + slots[2 * bond + 1]] = type;
            bondSums[a0] ^= change;
            bondSums[a1] ^= change;
            types[bond] = type;
        }


        /* gives another element to an atom of the subgraph, by the order in which the atoms came */
        private void retypeAtom(int index, int number)
        {
            hashes[index] = number;
        }


        /* takes the bond that was added last away from the subgraph, with the atoms that it has brought */
        private void pop()
        {
            size--;

            int a0 = ends[2 * size];
            int a1 = ends[2 * size + 1];

            sizes[a0]--;
            sizes[a1]--;

            neighborSums[a0] ^= a1;
            neighborSums[a1] ^= a0;
            bondSums[a0] ^= types[size];
            bondSums[a1] ^= types[size];

            for(int i = 0; i < brought[size]; i++)
                positions[atoms[--count]] = -1;
        }


        /*
         * Hashes two numbers with a few others, those from the given position of a list, which are ordered first, as
         * unsigned numbers.
         */
        private static int hash(int a, int b, int[] list, int offset, int size)
        {
            int end = offset + size;

            for(int i = offset + 1; i < end; i++)
            {
                int value = list[i];
                int j = i - 1;

                for(; j >= offset && Integer.compareUnsigned(list[j], value) > 0; j--)
                    list[j + 1] = list[j];

                list[j + 1] = value;
            }

            int seed = 0;
            seed = updateSeed(a, seed);
            seed = updateSeed(b, seed);

            for(int i = offset; i < end; i++)
                seed = updateSeed(list[i], seed);

            return seed;
        }


        /*
         * Hashes the subgraph; returns NONE for a subgraph that is not hashed.
         *
         * The leaves of a layer are taken in no order, as what they give their neighbours is ordered before it is
         * hashed, and a layer has two leaves on one bond only when they are the last two atoms of a tree.
         */
        private long hash()
        {
            /* a connected subgraph that has more bonds than atoms has more cycles than one */
            if(size > count)
                return NONE;

            int leaves = 0;

            for(int a = 0; a < count; a++)
            {
                degrees[a] = sizes[a];
                leftNeighbors[a] = neighborSums[a];
                leftBonds[a] = bondSums[a];
                coverSizes[a] = 0;
                removed[a] = false;
                leaf[a] = false;

                if(sizes[a] == 1)
                    layer[leaves++] = a;
            }


            /*
             * The leaves are removed until there is none left. A leaf has just one neighbour left, which is a leaf of
             * the same layer or no leaf of an earlier one (those are removed): so only the leaves of the layer need to
             * be marked as such.
             */
            while(leaves > 0)
            {
                for(int l = 0; l < leaves; l++)
                    leaf[layer[l]] = true;

                int added = 0;

                for(int l = 0; l < leaves; l++)
                {
                    int atom = layer[l];
                    int other = leftNeighbors[atom];
                    int bond = leftBonds[atom];

                    int result = hash(hashes[atom], bond, covers, atom * width, coverSizes[atom]);
                    removed[atom] = true;

                    /* two leaves on one bond are the last two atoms of a tree */
                    if(leaf[other])
                    {
                        pair[0] = result;
                        pair[1] = hash(hashes[other], bond, covers, other * width, coverSizes[other]);

                        return hash(PAIR, 0, pair, 0, 2);
                    }

                    covers[other * width + coverSizes[other]++] = result;
                    leftNeighbors[other] ^= atom;
                    leftBonds[other] ^= bond;

                    if(--degrees[other] == 1)
                        coming[added++] = other;
                }

                /* an atom whose last neighbour the layer has removed as well is no leaf of the next one */
                leaves = 0;

                for(int c = 0; c < added; c++)
                    if(degrees[coming[c]] == 1)
                        layer[leaves++] = coming[c];
            }


            int start = -1;

            for(int a = 0; a < count; a++)
            {
                if(removed[a])
                    continue;

                /* the last atom of a tree */
                if(degrees[a] == 0)
                    return hash(hashes[a], 0, covers, a * width, coverSizes[a]);

                /* there must be a single cycle (note that the graph is connected) */
                if(degrees[a] != 2)
                    return NONE;

                if(start == -1)
                    start = a;
            }

            if(start == -1)
                return NONE;

            return hashCycle(start);
        }


        /*
         * Hashes the single cycle that is left of the subgraph when its leaves are removed, from an atom of it: its
         * atoms, hashed with what they were given, and its bonds, read round the cycle from the atom and in the
         * direction that give the least sequence.
         */
        private int hashCycle(int start)
        {
            /* the cycle is walked round from its first neighbour of the start that is not removed */
            int index = start * width;

            while(removed[neighbors[index]])
                index++;

            int n = 0;
            int current = start;
            int next = neighbors[index];
            int type = bonds[index];

            cycle[n++] = hash(hashes[start], 0, covers, start * width, coverSizes[start]);

            while(true)
            {
                cycle[n++] = type;

                if(next == start)
                    break;

                cycle[n++] = hash(hashes[next], 0, covers, next * width, coverSizes[next]);

                /* the neighbour on the cycle that the walk has not come from, and the bond to it */
                int after = leftNeighbors[next] ^ current;
                type = leftBonds[next] ^ type;
                current = next;
                next = after;
            }

            /* the cycle three times in a row, so that it is read round from any place and in either direction */
            System.arraycopy(cycle, 0, cycle, n, n);
            System.arraycopy(cycle, 0, cycle, 2 * n, n);


            int minrot = 0;
            int mindir = -1;

            for(int rot = 0; rot < n; rot++)
            {
                for(int dir = -1; dir <= 1; dir += 2)
                {
                    for(int i = 0; i < n; i++)
                    {
                        int cmp = Integer.compareUnsigned(cycle[n + minrot + i * mindir], cycle[n + rot + i * dir]);

                        if(cmp < 0)
                            break; // must be ok

                        if(cmp == 0)
                            continue; // ok

                        // found better!
                        minrot = rot;
                        mindir = dir;
                        break;
                    }
                }
            }


            int seed = 0;

            for(int i = 0; i < n; i++)
                seed = updateSeed(cycle[n + minrot + i * mindir], seed);

            return seed;
        }
    }


    /*
     * Finds the subgraphs of a molecule: every connected set of the given numbers of its bonds, once. A subgraph is
     * grown from its bond of the least number by the bonds next to those it has, and a bond that was tried is
     * forbidden to the subgraphs that are found after it.
     */
    private static final class Walker
    {
        private final Molecule molecule;
        private final Hasher hasher;
        private final Counter counter = new Counter();
        private final Map<Integer, Set<Integer>> info;
        private final int lowerLen;
        private final int upperLen;

        private final int[][] nbrs;         /* the bonds next to each bond */
        private final int[] path;
        private final int[][] stacks;       /* the candidates of the subgraphs of each size */
        private final boolean[][] forbidden;

        /* what a molecule that stands for its tautomers is walked with */
        private final Variation variation;
        private final Alternatives alternatives;
        private final int[] variables;      /* where the path has its variable bonds */
        private final int[] doubles;        /* the variable bonds of the path that an atom has as double ones */
        private final int[] inside;         /* the variable bonds of the path that an atom has */
        private final int[] found = new int[SKELETON_ALTERNATIVE_LIMIT + 1];
        private final boolean[] choices;    /* by the choices of the orders of the variable bonds of the path */
        private final boolean[] partChoices;
        private boolean skipped = false;    /* whether a subgraph had too many alternatives */

        /* the variable atoms of the subgraph of a skeleton, as the hasher has them, and the choice that is tried */
        private final int[] variableAtoms;
        private final int[] chosen;


        private Walker(Molecule molecule, int lowerLen, int upperLen, Map<Integer, Set<Integer>> info,
                Variation variation, Alternatives alternatives)
        {
            this.molecule = molecule;
            this.hasher = new Hasher(molecule, Math.max(upperLen, 1));
            this.info = info;
            this.lowerLen = lowerLen;
            this.upperLen = upperLen;

            this.nbrs = getNeighborLists(molecule, variation);
            this.path = new int[Math.max(upperLen, 1)];
            this.stacks = new int[Math.max(upperLen, 1)][16];
            this.forbidden = new boolean[Math.max(upperLen, 1)][molecule.getBondCount()];

            this.variation = variation;
            this.alternatives = alternatives;
            this.variables = new int[Math.max(upperLen, 1)];
            this.doubles = variation != null ? new int[molecule.getAtomCount()] : null;
            this.inside = variation != null ? new int[molecule.getAtomCount()] : null;
            this.choices = variation != null ? new boolean[1 << Math.max(upperLen, 1)] : null;
            this.partChoices = variation != null ? new boolean[1 << Math.max(upperLen, 1)] : null;
            this.variableAtoms = new int[Math.max(upperLen, 1) + 1];
            this.chosen = new int[2 * Math.max(upperLen, 1) + 1];
        }


        private static int[][] getNeighborLists(Molecule molecule, Variation variation)
        {
            int[][] nbrs = new int[molecule.getBondCount()][8];
            int[] sizes = new int[molecule.getBondCount()];

            // create a list of neighbors for each bond
            for(int i = 0; i < molecule.getAtomCount(); i++)
            {
                if(!Variation.isWalkedAtom(molecule, variation, i))
                    continue;

                int[] bondedAtoms = molecule.getBondedAtoms(i);

                for(int l : bondedAtoms)
                {
                    if(!Variation.isWalkedAtom(molecule, variation, l))
                        continue;

                    int bid1 = molecule.getBond(i, l);

                    if(!Variation.isWalked(molecule, variation, bid1))
                        continue;

                    for(int k : bondedAtoms)
                    {
                        if(!Variation.isWalkedAtom(molecule, variation, k))
                            continue;

                        int bid2 = molecule.getBond(i, k);

                        if(!Variation.isWalked(molecule, variation, bid2))
                            continue;

                        if(bid1 != bid2)
                        {
                            if(sizes[bid1] == nbrs[bid1].length)
                                nbrs[bid1] = Arrays.copyOf(nbrs[bid1], 2 * sizes[bid1]);

                            nbrs[bid1][sizes[bid1]++] = bid2;
                        }
                    }
                }
            }

            for(int i = 0; i < nbrs.length; i++)
                nbrs[i] = Arrays.copyOf(nbrs[i], sizes[i]);

            return nbrs;
        }


        /* counts the subgraph of the first bonds of the path, which is the one that the hasher has */
        private void add(int length)
        {
            int count = 0;

            if(variation != null)
                for(int i = 0; i < length; i++)
                    if(variation.variable[path[i]])
                        variables[count++] = i;

            if(variation != null && variation.types != null)
            {
                int atomCount = 0;

                for(int i = 0; i < hasher.count; i++)
                    if(variation.elements[hasher.atoms[i]] != null)
                        variableAtoms[atomCount++] = i;

                if(count + atomCount > 0)
                {
                    addChoices(length, count, atomCount);
                    return;
                }
            }
            else if(count > 0)
            {
                addAlternatives(length, count);
                return;
            }

            long hash = hasher.hash();

            if(hash == NONE)
                return;

            counter.add((int) hash);

            if(info != null)
            {
                for(int i = 0; i < length; i++)
                {
                    setInfo(info, (int) hash, molecule.getBondAtom(path[i], 0));
                    setInfo(info, (int) hash, molecule.getBondAtom(path[i], 1));
                }
            }
        }


        /*
         * Tells which choices of the variable bonds of the path as single and double ones the tautomers can have by
         * the patterns of the orders of the bonds: the bonds of a part of the tautomerism have the orders that some
         * pattern of the part gives them, whatever the bonds of the other parts have; those of a part whose patterns
         * are not known can have any orders. Returns whether the patterns of all the parts of the bonds are known.
         */
        private boolean findChoices(int count)
        {
            Arrays.fill(choices, 0, 1 << count, false);
            choices[0] = true;

            boolean known = true;
            int taken = 0;

            for(int first = 0; first < count; first++)
            {
                if((taken >> first & 1) != 0)
                    continue;

                /* the bonds of the path that are of the part of this bond */
                int part = variation.parts[path[variables[first]]];
                int members = 0;

                for(int i = first; i < count; i++)
                    if(variation.parts[path[variables[i]]] == part)
                        members |= 1 << i;

                Arrays.fill(partChoices, 0, 1 << count, false);

                if(variation.patternCounts[part] > 0)
                {
                    for(int pattern = 0; pattern < variation.patternCounts[part]; pattern++)
                    {
                        int choice = 0;

                        for(int i = first; i < count; i++)
                            if((members >> i & 1) != 0)
                                choice |= (int) (variation.patterns[path[variables[i]]] >>> pattern & 1) << i;

                        partChoices[choice] = true;
                    }
                }
                else
                {
                    known = false;

                    /* all the choices of the bonds of the part: the subsets of its bonds */
                    for(int choice = members;; choice = choice - 1 & members)
                    {
                        partChoices[choice] = true;

                        if(choice == 0)
                            break;
                    }
                }

                /* every choice of the bonds taken so far goes with every choice of the bonds of the part */
                for(int choice = (1 << count) - 1; choice >= 0; choice--)
                {
                    if((choice & ~taken) != 0 || !choices[choice])
                        continue;

                    choices[choice] = false;

                    for(int other = members;; other = other - 1 & members)
                    {
                        if(partChoices[other])
                            choices[choice | other] = true;

                        if(other == 0)
                            break;
                    }
                }

                taken |= members;
            }

            return known;
        }


        /*
         * Takes the subgraph of the first bonds of the path that has variable bonds, whose hash differs among the
         * tautomers. The subgraph is hashed with every choice of its variable bonds as single and double ones that
         * a tautomer has, when the patterns of the orders are known for the parts of the tautomerism that the bonds
         * are of. Otherwise, with every such choice that the atoms of the bonds allow too: an atom has no more double
         * bonds than it needs, and no fewer than it needs when its other bonds of the tautomerism are double and it
         * has its most mobile hydrogens. Every tautomer has the subgraph with one of the hashes so found; a subgraph
         * that has one hash is counted as any other.
         */
        private void addAlternatives(int length, int count)
        {
            /* whether a subgraph is hashed does not depend on the types of its bonds */
            if(hasher.hash() == NONE)
                return;

            int size = 0;
            boolean known = findChoices(count);

            for(int choice = 0; choice < 1 << count; choice++)
            {
                if(!choices[choice] || !known && !isChoicePossible(choice, count))
                    continue;

                for(int i = 0; i < count; i++)
                    hasher.retype(variables[i], (choice >> i & 1) != 0 ? BondType.DOUBLE : BondType.SINGLE);

                int hash = (int) hasher.hash();
                int position = 0;

                while(position < size && found[position] < hash)
                    position++;

                if(position < size && found[position] == hash)
                    continue;

                if(size == ALTERNATIVE_LIMIT)
                {
                    skipped = true;
                    return;
                }

                System.arraycopy(found, position, found, position + 1, size - position);
                found[position] = hash;
                size++;
            }

            if(size == 0)
                return;

            Set<Integer> atoms = null;

            if(size > 1)
                atoms = alternatives.get(found, size);
            else
                counter.add(found[0]);

            if(size == 1 && info != null)
            {
                atoms = info.get(found[0]);

                if(atoms == null)
                    info.put(found[0], atoms = new HashSet<Integer>());
            }

            if(atoms != null)
            {
                for(int i = 0; i < length; i++)
                {
                    atoms.add(molecule.getBondAtom(path[i], 0));
                    atoms.add(molecule.getBondAtom(path[i], 1));
                }
            }
        }


        /*
         * Takes the subgraph of the first bonds of the path of a skeleton that has variable bonds or atoms: it is
         * hashed with every choice of the types of the bonds and of the elements of the atoms, each of which can be
         * chosen whatever the others are. Every molecule matching the pattern of the skeleton has the subgraph with
         * one of the hashes so found, unless there are too many of them to be used.
         */
        private void addChoices(int length, int bondCount, int atomCount)
        {
            if(hasher.hash() == NONE)
                return;

            long combinations = 1;

            for(int i = 0; i < bondCount; i++)
                combinations *= variation.types[path[variables[i]]].length;

            for(int i = 0; i < atomCount; i++)
                combinations *= variation.elements[hasher.atoms[variableAtoms[i]]].length;

            if(combinations > CHOICE_LIMIT)
            {
                skipped = true;
                return;
            }

            int total = bondCount + atomCount;
            int size = 0;

            for(int i = 0; i < total; i++)
                chosen[i] = 0;

            while(true)
            {
                for(int i = 0; i < bondCount; i++)
                    hasher.retype(variables[i], variation.types[path[variables[i]]][chosen[i]]);

                for(int i = 0; i < atomCount; i++)
                    hasher.retypeAtom(variableAtoms[i],
                            variation.elements[hasher.atoms[variableAtoms[i]]][chosen[bondCount + i]]);

                int hash = (int) hasher.hash();
                int position = 0;

                while(position < size && found[position] < hash)
                    position++;

                if(position == size || found[position] != hash)
                {
                    if(size == SKELETON_ALTERNATIVE_LIMIT)
                    {
                        skipped = true;
                        return;
                    }

                    System.arraycopy(found, position, found, position + 1, size - position);
                    found[position] = hash;
                    size++;
                }

                /* the next choice */
                int item = 0;

                while(item < total)
                {
                    int limit = item < bondCount ? variation.types[path[variables[item]]].length
                            : variation.elements[hasher.atoms[variableAtoms[item - bondCount]]].length;

                    if(++chosen[item] < limit)
                        break;

                    chosen[item++] = 0;
                }

                if(item == total)
                    break;
            }

            Set<Integer> atoms = null;

            if(size > 1)
                atoms = alternatives.get(found, size);
            else
                counter.add(found[0]);

            if(size == 1 && info != null)
            {
                atoms = info.get(found[0]);

                if(atoms == null)
                    info.put(found[0], atoms = new HashSet<Integer>());
            }

            if(atoms != null)
            {
                for(int i = 0; i < length; i++)
                {
                    atoms.add(molecule.getBondAtom(path[i], 0));
                    atoms.add(molecule.getBondAtom(path[i], 1));
                }
            }
        }


        /* tells whether the atoms of the variable bonds of the path allow a choice of the orders of the bonds */
        private boolean isChoicePossible(int choice, int count)
        {
            for(int i = 0; i < count; i++)
            {
                for(int end = 0; end < 2; end++)
                {
                    int atom = molecule.getBondAtom(path[variables[i]], end);

                    inside[atom]++;
                    doubles[atom] += choice >> i & 1;
                }
            }

            boolean possible = true;

            for(int i = 0; i < count; i++)
            {
                for(int end = 0; end < 2; end++)
                {
                    int atom = molecule.getBondAtom(path[variables[i]], end);

                    if(doubles[atom] > variation.needs[atom] || doubles[atom] + variation.bonds[atom]
                            - inside[atom] < variation.needs[atom] - variation.mobiles[atom])
                        possible = false;
                }
            }

            for(int i = 0; i < count; i++)
            {
                for(int end = 0; end < 2; end++)
                {
                    int atom = molecule.getBondAtom(path[variables[i]], end);

                    inside[atom] = 0;
                    doubles[atom] = 0;
                }
            }

            return possible;
        }


        /*
         * Takes the subgraph of the first bonds of the path and extends it by the candidates, which the subgraphs so
         * found extend further by their own ones.
         */
        private void walk(int length, int[] cands, int candCount, boolean[] forbidden)
        {
            if(length >= lowerLen && length <= upperLen)
                add(length);

            // end case for recursion
            if(length >= upperLen)
                return;

            // we have the candidates that can be used to add to the existing path try extending the subgraphs
            while(candCount != 0)
            {
                int next = cands[--candCount]; // start with the last one in the candidate list

                if(!forbidden[next])
                {
                    // this bond should not appear in the later subgraphs
                    forbidden[next] = true;

                    // update a local stack before the next recursive call
                    int[] stack = stacks[length];

                    if(stack.length < candCount + nbrs[next].length)
                        stack = stacks[length] = new int[2 * (candCount + nbrs[next].length)];

                    System.arraycopy(cands, 0, stack, 0, candCount);
                    int stackCount = candCount;

                    for(int bid : nbrs[next])
                        if(!forbidden[bid])
                            stack[stackCount++] = bid;

                    path[length] = next;
                    hasher.push(next);

                    System.arraycopy(forbidden, 0, this.forbidden[length], 0, forbidden.length);
                    walk(length + 1, stack, stackCount, this.forbidden[length]);

                    hasher.pop();
                }
            }
        }


        private void walk()
        {
            if(upperLen < 1)
                return;

            boolean[] started = new boolean[molecule.getBondCount()];

            // start paths at each bond:
            for(int i = 0; i < molecule.getBondCount(); i++)
            {
                if(!Variation.isWalked(molecule, variation, i))
                    continue;

                if(!Variation.isWalkedAtom(molecule, variation, molecule.getBondAtom(i, 0)))
                    continue;

                if(!Variation.isWalkedAtom(molecule, variation, molecule.getBondAtom(i, 1)))
                    continue;

                // do not come back to this bond in the later subgraphs
                started[i] = true;

                // start the recursive path building with the current bond
                path[0] = i;
                hasher.push(i);

                // neighbors of this bond are the next candidates
                int[] stack = stacks[0];

                if(stack.length < nbrs[i].length)
                    stack = stacks[0] = new int[2 * nbrs[i].length];

                System.arraycopy(nbrs[i], 0, stack, 0, nbrs[i].length);
                System.arraycopy(started, 0, forbidden[0], 0, started.length);

                walk(1, stack, nbrs[i].length, forbidden[0]);

                hasher.pop();
            }
        }
    }


    private static final int fragmentWalk(Molecule molecule, Variation variation, int atom, boolean[] visitedAtoms,
            boolean[] visitedBonds, int visited)
    {
        visitedAtoms[atom] = true;

        if(!Variation.isWalkedAtom(molecule, variation, atom))
            return visited;

        for(int other : molecule.getBondedAtoms(atom))
        {
            if(!Variation.isWalkedAtom(molecule, variation, other))
                continue;

            int bond = molecule.getBond(atom, other);

            if(!Variation.isWalked(molecule, variation, bond))
                continue;

            if(!visitedBonds[bond])
            {
                visitedBonds[bond] = true;
                visited++;
            }

            if(!visitedAtoms[other])
                visited = fragmentWalk(molecule, variation, other, visitedAtoms, visitedBonds, visited);
        }

        return visited;
    }


    public static final Map<Integer, Integer> getFingerprint(Molecule molecule, int minLen, int maxLen,
            boolean forQuery, Map<Integer, Set<Integer>> info)
    {
        return getFingerprint(molecule, minLen, maxLen, forQuery, info, (Variation) null, null);
    }


    /*
     * The fingerprint of a molecule that stands for its tautomers, when its tautomerism is given: the subgraphs that
     * have the same hash in all the tautomers are counted, and those that have not are given with their alternatives.
     */
    public static final Map<Integer, Integer> getFingerprint(Molecule molecule, int minLen, int maxLen,
            boolean forQuery, Map<Integer, Set<Integer>> info, Tautomerism tautomerism, Alternatives alternatives)
    {
        return getFingerprint(molecule, minLen, maxLen, forQuery, info,
                tautomerism != null ? new Variation(molecule, tautomerism) : null, alternatives);
    }


    /*
     * The fingerprint of the skeleton of a pattern whose atoms can be of the given elements and whose bonds can be
     * of the given types, where those are a few (an atom or a bond that has none given is what the molecule says):
     * the subgraphs that have one hash whatever is chosen are counted, and the others are given with their
     * alternatives.
     */
    public static final Map<Integer, Integer> getFingerprint(Molecule molecule, int minLen, int maxLen,
            Map<Integer, Set<Integer>> info, int[][] elements, int[][] types, Alternatives alternatives)
    {
        return getFingerprint(molecule, minLen, maxLen, true, info, new Variation(molecule, elements, types),
                alternatives);
    }


    private static final Map<Integer, Integer> getFingerprint(Molecule molecule, int minLen, int maxLen,
            boolean forQuery, Map<Integer, Set<Integer>> info, Variation variation, Alternatives alternatives)
    {

        if(forQuery)
        {
            int minQueryLen = maxLen;

            boolean[] visitedAtoms = new boolean[molecule.getAtomCount()];
            boolean[] visitedBonds = new boolean[molecule.getBondCount()];

            for(int a = 0; a < molecule.getAtomCount(); a++)
            {
                if(!visitedAtoms[a])
                {
                    int visited = fragmentWalk(molecule, variation, a, visitedAtoms, visitedBonds, 0);

                    if(visited > 0 && visited < minQueryLen && visited >= minLen)
                        minQueryLen = visited;
                }
            }

            minLen = minQueryLen;
        }


        Walker walker = new Walker(molecule, minLen, maxLen, info, variation, alternatives);
        walker.walk();

        Map<Integer, Integer> fp = walker.counter.toMap();

        /*
         * The largest subgraphs of a query tell the most, and a molecule that has them has the smaller ones. Of a
         * query that stands for its tautomers, however, a large subgraph may have too many alternatives to be used;
         * the smaller subgraphs, which have fewer, are taken as well then.
         */
        if(forQuery && walker.skipped && minLen > 1)
        {
            Walker small = new Walker(molecule, 1, minLen - 1, info, variation, alternatives);
            small.walk();

            for(Map.Entry<Integer, Integer> entry : small.counter.toMap().entrySet())
                fp.merge(entry.getKey(), entry.getValue(), Integer::sum);
        }

        return fp;
    }
}
