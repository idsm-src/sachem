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

import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.Set;
import cz.iocb.sachem.molecule.Molecule;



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

        /* the atoms of the subgraph, by which the other arrays are indexed, in the order in which they came */
        private final int[] atoms;
        private int count;

        /* where the atoms of the molecule are among the atoms of the subgraph, -1 for those that are not there */
        private final int[] positions;

        /* the bonds of the subgraph in the order in which they were added: their atoms, and how many of them came */
        private final int[] ends;
        private final int[] brought;
        private int size;

        private final int[] hashes;         /* the hashes of the atoms themselves */
        private final int[] sizes;          /* the numbers of the neighbours of the atoms in the subgraph */
        private final int[][] neighbors;
        private final int[][] bonds;        /* the hashes of the bonds to the neighbours */

        /* what the removal of the leaves works with */
        private final int[] degrees;        /* the numbers of the neighbours that are not removed */
        private final int[][] covers;       /* the hashes of the leaves that were removed from the atoms */
        private final int[] coverSizes;
        private final boolean[] removed;
        private final boolean[] leaf;       /* the atoms of the layer of leaves that is being removed */
        private final int[] layer;
        private final int[] cycle;
        private final int[] pair = new int[2];


        private Hasher(Molecule molecule, int maxBonds)
        {
            /* a connected subgraph has at most one atom more than it has bonds */
            int maxAtoms = maxBonds + 1;

            this.molecule = molecule;
            this.atoms = new int[maxAtoms];
            this.positions = new int[molecule.getAtomCount()];
            this.ends = new int[2 * maxBonds];
            this.brought = new int[maxBonds];
            this.hashes = new int[maxAtoms];
            this.sizes = new int[maxAtoms];
            this.neighbors = new int[maxAtoms][maxBonds];
            this.bonds = new int[maxAtoms][maxBonds];
            this.degrees = new int[maxAtoms];
            this.covers = new int[maxAtoms][maxBonds];
            this.coverSizes = new int[maxAtoms];
            this.removed = new boolean[maxAtoms];
            this.leaf = new boolean[maxAtoms];
            this.layer = new int[maxAtoms];
            this.cycle = new int[2 * maxAtoms];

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

            neighbors[a0][sizes[a0]] = a1;
            bonds[a0][sizes[a0]++] = type;

            neighbors[a1][sizes[a1]] = a0;
            bonds[a1][sizes[a1]++] = type;

            ends[2 * size] = a0;
            ends[2 * size + 1] = a1;
            brought[size++] = count - before;
        }


        /* takes the bond that was added last away from the subgraph, with the atoms that it has brought */
        private void pop()
        {
            size--;

            sizes[ends[2 * size]]--;
            sizes[ends[2 * size + 1]]--;

            for(int i = 0; i < brought[size]; i++)
                positions[atoms[--count]] = -1;
        }


        /* hashes two numbers with a few others, which are ordered first, as unsigned numbers */
        private static int hash(int a, int b, int[] list, int size)
        {
            for(int i = 1; i < size; i++)
            {
                int value = list[i];
                int j = i - 1;

                for(; j >= 0 && Integer.compareUnsigned(list[j], value) > 0; j--)
                    list[j + 1] = list[j];

                list[j + 1] = value;
            }

            int seed = 0;
            seed = updateSeed(a, seed);
            seed = updateSeed(b, seed);

            for(int i = 0; i < size; i++)
                seed = updateSeed(list[i], seed);

            return seed;
        }


        /*
         * Hashes the subgraph; returns NONE for a subgraph that is not hashed.
         */
        private long hash()
        {
            /* a connected subgraph that has more bonds than atoms has more cycles than one */
            if(size > count)
                return NONE;

            for(int a = 0; a < count; a++)
            {
                degrees[a] = sizes[a];
                coverSizes[a] = 0;
                removed[a] = false;
            }


            /* the leaves are removed until there is none left */
            while(true)
            {
                int leaves = 0;

                for(int a = 0; a < count; a++)
                    if(leaf[a] = !removed[a] && degrees[a] == 1)
                        layer[leaves++] = a;

                if(leaves == 0)
                    break;

                for(int l = 0; l < leaves; l++)
                {
                    int atom = layer[l];
                    int index = 0;

                    /* a leaf has just one neighbour left */
                    while(removed[neighbors[atom][index]])
                        index++;

                    int other = neighbors[atom][index];
                    int bond = bonds[atom][index];

                    int result = hash(hashes[atom], bond, covers[atom], coverSizes[atom]);
                    removed[atom] = true;

                    /* two leaves on one bond are the last two atoms of a tree */
                    if(leaf[other])
                    {
                        pair[0] = result;
                        pair[1] = hash(hashes[other], bond, covers[other], coverSizes[other]);

                        return hash(PAIR, 0, pair, 2);
                    }

                    covers[other][coverSizes[other]++] = result;
                    degrees[other]--;
                }
            }


            int start = -1;

            for(int a = 0; a < count; a++)
            {
                if(removed[a])
                    continue;

                /* the last atom of a tree */
                if(degrees[a] == 0)
                    return hash(hashes[a], 0, covers[a], coverSizes[a]);

                /* there must be a single cycle (note that the graph is connected) */
                if(degrees[a] != 2)
                    return NONE;

                if(start == -1)
                    start = a;
            }

            if(start == -1)
                return NONE;


            int n = 0;
            int current = start;
            int last = -1;

            cycle[n++] = hash(hashes[start], 0, covers[start], coverSizes[start]);

            while(true)
            {
                int index = 0;

                /* the neighbour on the cycle that the walk has not come from */
                while(removed[neighbors[current][index]] || neighbors[current][index] == last)
                    index++;

                int next = neighbors[current][index];
                cycle[n++] = bonds[current][index];

                if(next == start)
                    break;

                cycle[n++] = hash(hashes[next], 0, covers[next], coverSizes[next]);
                last = current;
                current = next;
            }


            int minrot = 0;
            int mindir = -1;

            for(int rot = 0; rot < n; rot++)
            {
                for(int dir = -1; dir <= 1; dir += 2)
                {
                    for(int i = 0; i < n; i++)
                    {
                        int cmp = Integer.compareUnsigned(cycle[(n + minrot + i * mindir) % n],
                                cycle[(n + rot + i * dir) % n]);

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
                seed = updateSeed(cycle[(n + minrot + i * mindir) % n], seed);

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


        private Walker(Molecule molecule, int lowerLen, int upperLen, Map<Integer, Set<Integer>> info)
        {
            this.molecule = molecule;
            this.hasher = new Hasher(molecule, Math.max(upperLen, 1));
            this.info = info;
            this.lowerLen = lowerLen;
            this.upperLen = upperLen;

            this.nbrs = getNeighborLists(molecule);
            this.path = new int[Math.max(upperLen, 1)];
            this.stacks = new int[Math.max(upperLen, 1)][16];
            this.forbidden = new boolean[Math.max(upperLen, 1)][molecule.getBondCount()];
        }


        private static int[][] getNeighborLists(Molecule molecule)
        {
            int[][] nbrs = new int[molecule.getBondCount()][8];
            int[] sizes = new int[molecule.getBondCount()];

            // create a list of neighbors for each bond
            for(int i = 0; i < molecule.getAtomCount(); i++)
            {
                if(molecule.getAtomNumber(i) <= Molecule.AtomType.H)
                    continue;

                int[] bondedAtoms = molecule.getBondedAtoms(i);

                for(int l : bondedAtoms)
                {
                    if(molecule.getAtomNumber(l) <= Molecule.AtomType.H)
                        continue;

                    int bid1 = molecule.getBond(i, l);

                    if(molecule.getBondType(bid1) > Molecule.BondType.AROMATIC)
                        continue;

                    for(int k : bondedAtoms)
                    {
                        if(molecule.getAtomNumber(k) <= Molecule.AtomType.H)
                            continue;

                        int bid2 = molecule.getBond(i, k);

                        if(molecule.getBondType(bid2) > Molecule.BondType.AROMATIC)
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
                if(molecule.getBondType(i) > Molecule.BondType.AROMATIC)
                    continue;

                if(molecule.getAtomNumber(molecule.getBondAtom(i, 0)) <= Molecule.AtomType.H)
                    continue;

                if(molecule.getAtomNumber(molecule.getBondAtom(i, 1)) <= Molecule.AtomType.H)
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


    private static final int fragmentWalk(Molecule molecule, int atom, boolean[] visitedAtoms, boolean[] visitedBonds,
            int visited)
    {
        visitedAtoms[atom] = true;

        if(molecule.getAtomNumber(atom) <= Molecule.AtomType.H)
            return visited;

        for(int other : molecule.getBondedAtoms(atom))
        {
            if(molecule.getAtomNumber(other) <= Molecule.AtomType.H)
                continue;

            int bond = molecule.getBond(atom, other);

            if(molecule.getBondType(bond) > Molecule.BondType.AROMATIC)
                continue;

            if(!visitedBonds[bond])
            {
                visitedBonds[bond] = true;
                visited++;
            }

            if(!visitedAtoms[other])
                visited = fragmentWalk(molecule, other, visitedAtoms, visitedBonds, visited);
        }

        return visited;
    }


    public static final Map<Integer, Integer> getFingerprint(Molecule molecule, int minLen, int maxLen,
            boolean forQuery, Map<Integer, Set<Integer>> info)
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
                    int visited = fragmentWalk(molecule, a, visitedAtoms, visitedBonds, 0);

                    if(visited > 0 && visited < minQueryLen && visited >= minLen)
                        minQueryLen = visited;
                }
            }

            minLen = minQueryLen;
        }


        Walker walker = new Walker(molecule, minLen, maxLen, info);
        walker.walk();

        return walker.counter.toMap();
    }
}
