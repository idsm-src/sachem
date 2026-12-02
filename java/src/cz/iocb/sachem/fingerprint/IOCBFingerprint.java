package cz.iocb.sachem.fingerprint;

import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Map.Entry;
import java.util.Set;
import cz.iocb.sachem.molecule.BinaryMolecule;
import cz.iocb.sachem.molecule.Molecule;



public class IOCBFingerprint extends Fingerprint
{
    /* the subgraphs of a substructure fingerprint have at most so many bonds */
    private static final int subgraphSize = 7;

    /* a feature that a molecule has many times gets at most so many bits, one for each doubling of its count */
    private static final int featureBits = 5;


    private static final void processElements(Map<Integer, Integer> var, Map<Integer, Set<Integer>> vari, int n,
            Set<Integer> fp, int maxFeatLogCount, boolean forQuery, Map<Integer, Set<Integer>> info)
    {
        for(Entry<Integer, Integer> i : var.entrySet())
        {
            int h = i.getKey();
            int cnt = i.getValue();

            if(forQuery)
            {
                int lc = 0;

                for(int c = 0; cnt != 0 && c < maxFeatLogCount; c++, cnt /= 2)
                    lc = c;

                int hsh = hash(n, lc, h);
                fp.add(hsh);

                if(info != null)
                    setInfo(info, hsh, vari.get(h));
            }
            else
            {
                for(int c = 0; cnt != 0 && c < maxFeatLogCount; c++, cnt /= 2)
                {
                    int hsh = hash(n, c, h);

                    fp.add(hsh);

                    if(info != null)
                        setInfo(info, hsh, vari.get(h));
                }
            }
        }
    }


    public static final Set<Integer> getSubstructureFingerprint(Molecule molecule, int graphSize, int maxFeatLogCount,
            boolean forQuery, Map<Integer, Set<Integer>> info)
    {
        Set<Integer> fp = new HashSet<Integer>();

        Map<Integer, Set<Integer>> sgi = info != null ? new HashMap<Integer, Set<Integer>>() : null;
        Map<Integer, Integer> sg = SGFingerprint.getFingerprint(molecule, 0, graphSize, forQuery, sgi);
        processElements(sg, sgi, 1, fp, maxFeatLogCount, forQuery, info);

        Map<Integer, Set<Integer>> crngi = info != null ? new HashMap<Integer, Set<Integer>>() : null;
        Map<Integer, Integer> crng = CRNGFingerprint.getFingerprint(molecule, crngi);
        processElements(crng, crngi, 2, fp, maxFeatLogCount, forQuery, info);

        Map<Integer, Set<Integer>> atomi = info != null ? new HashMap<Integer, Set<Integer>>() : null;
        Map<Integer, Integer> atom = AtomFingerprint.getFingerprint(molecule, atomi);
        processElements(atom, atomi, 3, fp, maxFeatLogCount, forQuery, info);

        return fp;
    }


    /* adds the bits of the features of one kind to the others; returns the number of the bits that are there then */
    private static final int addBits(Map<Integer, Integer> features, int n, int[] bits, int count)
    {
        for(Entry<Integer, Integer> feature : features.entrySet())
        {
            int h = feature.getKey();
            int cnt = feature.getValue();

            for(int c = 0; cnt != 0 && c < featureBits; c++, cnt /= 2)
                bits[count++] = hash(n, c, h);
        }

        return count;
    }


    /*
     * The bits of the substructure fingerprint of a molecule that is indexed, each of them once. They are the bits
     * that the method above gives for a molecule that is no query, but they are not kept in a collection: a molecule
     * has about a thousand of them, and every indexed molecule passes through here.
     */
    public static int[] getSubstructureFingerprint(BinaryMolecule molecule)
    {
        Map<Integer, Integer> sg = SGFingerprint.getFingerprint(molecule, 0, subgraphSize, false, null);
        Map<Integer, Integer> crng = CRNGFingerprint.getFingerprint(molecule, null);
        Map<Integer, Integer> atom = AtomFingerprint.getFingerprint(molecule, null);

        int[] bits = new int[featureBits * (sg.size() + crng.size() + atom.size())];
        int count = 0;

        count = addBits(sg, 1, bits, count);
        count = addBits(crng, 2, bits, count);
        count = addBits(atom, 3, bits, count);

        /* different features may have the same bit */
        Arrays.sort(bits, 0, count);

        int size = 0;

        for(int i = 0; i < count; i++)
            if(i == 0 || bits[i] != bits[i - 1])
                bits[size++] = bits[i];

        return Arrays.copyOf(bits, size);
    }


    public static Set<Integer> getSubstructureFingerprint(BinaryMolecule molecule, Map<Integer, Set<Integer>> info)
    {
        return getSubstructureFingerprint(molecule, subgraphSize, featureBits, true, info);
    }


    public static final List<List<Integer>> getSimilarityFingerprint(Molecule molecule, int circSize)
    {
        return RCFingerprint.getFingerprint(molecule, 0, circSize);
    }
}
