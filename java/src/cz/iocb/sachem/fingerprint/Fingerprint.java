package cz.iocb.sachem.fingerprint;

import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import cz.iocb.sachem.molecule.Molecule;



public abstract class Fingerprint
{
    protected static final void setFp(Map<Integer, Integer> fp, int hash)
    {
        Integer value = fp.get(hash);

        if(value == null)
            fp.put(hash, 1);
        else
            fp.put(hash, value + 1);
    }


    protected static final void setFp(Map<Integer, Integer> fp, int hash, int size)
    {
        Integer value = fp.get(hash);

        if(value == null)
            fp.put(hash, size);
        else
            fp.put(hash, value + size);
    }


    protected static final void setInfo(Map<Integer, Set<Integer>> info, int hash, int atom)
    {
        Set<Integer> set = info.get(hash);

        if(set == null)
        {
            set = new HashSet<Integer>();
            info.put(hash, set);
        }

        set.add(atom);
    }


    protected static final void setInfo(Map<Integer, Set<Integer>> info, int hash, Set<Integer> atoms)
    {
        Set<Integer> set = info.get(hash);

        if(set == null)
        {
            set = new HashSet<Integer>();
            info.put(hash, set);
        }

        set.addAll(atoms);
    }


    protected static final int hashAtom(Molecule molecule, int atom)
    {
        return molecule.getAtomNumber(atom);
    }


    protected static final int hashBond(Molecule molecule, int bond)
    {
        return molecule.getBondType(bond);
    }


    protected static final int hash(int a, int b)
    {
        int seed = 0;
        seed = updateSeed(a, seed);
        seed = updateSeed(b, seed);
        return seed;
    }


    protected static final int hash(int a, int b, int c)
    {
        int seed = 0;
        seed = updateSeed(a, seed);
        seed = updateSeed(b, seed);
        seed = updateSeed(c, seed);
        return seed;
    }


    protected static final int hash(int a, int b, List<Integer> l)
    {
        Collections.sort(l, Integer::compareUnsigned);

        int seed = 0;
        seed = updateSeed(a, seed);
        seed = updateSeed(b, seed);

        for(int i : l)
            seed = updateSeed(i, seed);

        return seed;
    }


    /*
     * Combines a number with a seed. The combination was written over the unsigned numbers widened to longs, of which
     * only the low bits make the result, and those of a sum and of a product depend on the low bits of the operands
     * alone: so it is computed with integers that wrap, which gives the same.
     */
    protected static final int updateSeed(int x, int seed)
    {
        seed ^= x * 0x9E3779B1 + 0x9E3779B9 + (seed << 6) + (seed >>> 2);
        return seed;
    }
}
