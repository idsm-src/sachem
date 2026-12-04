package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.TimeoutException;
import org.apache.lucene.index.BinaryDocValues;
import org.apache.lucene.index.DocValues;
import org.apache.lucene.index.IndexReader;
import org.apache.lucene.index.LeafReaderContext;
import org.apache.lucene.index.PostingsEnum;
import org.apache.lucene.index.Terms;
import org.apache.lucene.index.TermsEnum;
import org.apache.lucene.search.ConjunctionUtils;
import org.apache.lucene.search.DisjunctionMaxQuery;
import org.apache.lucene.search.DocIdSetIterator;
import org.apache.lucene.search.Explanation;
import org.apache.lucene.search.FieldExistsQuery;
import org.apache.lucene.search.IndexSearcher;
import org.apache.lucene.search.Query;
import org.apache.lucene.search.QueryVisitor;
import org.apache.lucene.search.ScoreMode;
import org.apache.lucene.search.Scorer;
import org.apache.lucene.search.ScorerSupplier;
import org.apache.lucene.search.TwoPhaseIterator;
import org.apache.lucene.search.Weight;
import org.apache.lucene.util.BitSetIterator;
import org.apache.lucene.util.Bits;
import org.apache.lucene.util.BytesRef;
import org.apache.lucene.util.FixedBitSet;
import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import cz.iocb.sachem.fingerprint.AtomKinds;
import cz.iocb.sachem.fingerprint.IOCBFingerprint;
import cz.iocb.sachem.fingerprint.IOCBFingerprint.Features;
import cz.iocb.sachem.molecule.AromaticityMode;
import cz.iocb.sachem.molecule.BinaryMolecule;
import cz.iocb.sachem.molecule.BinaryMoleculeBuilder;
import cz.iocb.sachem.molecule.ChargeMode;
import cz.iocb.sachem.molecule.IsotopeMode;
import cz.iocb.sachem.molecule.Molecule.BondType;
import cz.iocb.sachem.molecule.MoleculeCreator;
import cz.iocb.sachem.molecule.MoleculeCreator.QueryMolecule;
import cz.iocb.sachem.molecule.NativeIsomorphism;
import cz.iocb.sachem.molecule.NativeIsomorphism.IterationLimitExceededException;
import cz.iocb.sachem.molecule.RadicalMode;
import cz.iocb.sachem.molecule.SearchMode;
import cz.iocb.sachem.molecule.SmartsQuery;
import cz.iocb.sachem.molecule.StereoMode;
import cz.iocb.sachem.molecule.TautomerMode;
import cz.iocb.sachem.molecule.Tautomerism;



public class SubstructureQuery extends Query
{
    private final String field;
    private final String query;
    private final SearchMode searchMode;
    private final ChargeMode chargeMode;
    private final IsotopeMode isotopeMode;
    private final RadicalMode radicalMode;
    private final StereoMode stereoMode;
    private final AromaticityMode aromaticityMode;
    private final TautomerMode tautomerMode;
    private final long iterationLimit;
    private final Query subquery;
    private final ArrayList<SingleSubstructureQuery> singles;
    final String name;

    /*
     * What an estimate may read of an index: the molecules that have the rarest of the features that select the
     * candidates of a query, which a search has to read all, and the candidates that it matches with the query; and
     * the iterations that matching a candidate may take, after which the candidate is taken to match.
     */
    private static final long estimateCost = 50000;
    private static final long estimateIterations = 10000;

    /*
     * The candidates that an estimate matches: so many at first, and more and more of them as long as fewer than so
     * many of those matched do match.
     */
    private static final int[] estimateMatches = { 32, 256, 2048 };
    private static final int estimateFewFound = 8;

    /* the parts of a segment that an estimate reads when it may not read it whole */
    private static final int estimateParts = 8;

    /* the last estimate, with the key of the reader of the index that it holds for */
    private Object estimateKey = null;
    private double estimateValue;


    public SubstructureQuery(String field, String query, SearchMode searchMode, ChargeMode chargeMode,
            IsotopeMode isotopeMode, RadicalMode radicalMode, StereoMode stereoMode, AromaticityMode aromaticityMode,
            TautomerMode tautomerMode, long iterationLimit) throws CDKException, IOException, TimeoutException
    {
        this.field = field;
        this.query = query;
        this.searchMode = searchMode;
        this.chargeMode = chargeMode;
        this.isotopeMode = isotopeMode;
        this.radicalMode = radicalMode;
        this.stereoMode = stereoMode;
        this.aromaticityMode = aromaticityMode;
        this.tautomerMode = tautomerMode;
        this.iterationLimit = iterationLimit;

        /*
         * A SMARTS pattern says by itself what it asks of the atoms and the bonds of a molecule, so the modes that
         * say how a molecule of a query is taken do not apply to it, but the one that says whether the stereo is
         * looked at; its tautomers cannot be made at all.
         */
        if(searchMode == SearchMode.SMARTS)
        {
            if(tautomerMode != TautomerMode.IGNORE)
                throw new CDKException("the tautomers of a SMARTS pattern cannot be searched");

            SmartsQuery smarts = new SmartsQuery(query, stereoMode == StereoMode.STRICT);
            SingleSubstructureQuery single = new SingleSubstructureQuery(smarts);

            this.name = "";
            this.singles = new ArrayList<SingleSubstructureQuery>(1);
            this.singles.add(single);
            this.subquery = single;
            return;
        }

        /* the tautomers of a molecule are searched at once, as one molecule, wherever they can be */
        QueryMolecule queryMolecules = MoleculeCreator.translateQuery(query, chargeMode, isotopeMode, radicalMode,
                stereoMode, aromaticityMode, tautomerMode, true, searchMode == SearchMode.EXACT);

        this.name = queryMolecules.name;

        int size = queryMolecules.tautomers.size() + queryMolecules.tautomerisms.size();
        ArrayList<Query> subqueries = new ArrayList<Query>(size);
        this.singles = new ArrayList<SingleSubstructureQuery>(size);

        for(IAtomContainer molecule : queryMolecules.tautomers)
        {
            SingleSubstructureQuery single = new SingleSubstructureQuery(molecule, null);

            subqueries.add(single);
            singles.add(single);
        }

        for(Tautomerism tautomerism : queryMolecules.tautomerisms)
        {
            SingleSubstructureQuery single = new SingleSubstructureQuery(tautomerism.molecule, tautomerism);

            subqueries.add(single);
            singles.add(single);
        }

        this.subquery = new DisjunctionMaxQuery(subqueries, 0);
    }


    /*
     * Estimates the fraction of the molecules of an index that the query finds, for the planner of the database and
     * for a search that only probes the index.
     *
     * No more molecules match a query than have the rarest of its fingerprint features, whose frequency is taken from
     * the largest segment, as a sample of the index. That bound is close for a query that many molecules match, but
     * a query that few molecules match has mostly features that many more molecules have. So the candidates of the
     * query are counted as a search selects them, by the features together, and some of them are matched with the
     * query (see SingleSubstructureQuery.estimate): in the whole index when the query has so few candidates that it
     * costs little, in a sample of it otherwise, where the bound still holds. The molecules that a query is searched
     * as are counted together. The last estimate is kept: the planner asks for it, and then a search that probes
     * does.
     */
    public synchronized double estimate(IndexSearcher searcher) throws IOException
    {
        IndexReader.CacheHelper helper = searcher.getIndexReader().getReaderCacheHelper();
        Object key = helper != null ? helper.getKey() : null;

        if(estimateKey != null && key == estimateKey)
            return estimateValue;

        LeafReaderContext sample = getSample(searcher);

        if(sample == null)
            return 0;

        double fraction = 0;

        for(SingleSubstructureQuery single : singles)
        {
            long least = Long.MAX_VALUE;

            if(single.features.bits.length > 0)
                for(int frequency : single.getSampleFrequencies(sample))
                    least = Math.min(least, frequency);

            /* no more molecules match a pattern than have atoms of the kinds that an atom of the pattern can be */
            KindTerms kinds = single.smarts != null ? single.findKindTerms(sample) : null;

            if(kinds != null)
                for(long frequency : kinds.frequencies)
                    least = Math.min(least, frequency);

            double bound = least == Long.MAX_VALUE ? 1 : least / (double) sample.reader().maxDoc();

            fraction += single.estimate(searcher, Math.max(estimateCost / singles.size(), 1), bound);
        }

        estimateValue = Math.min(fraction, 1);
        estimateKey = key;

        return estimateValue;
    }


    /*
     * The largest segment of an index, which is taken as a sample of the index: looking every bit of a fingerprint up
     * in every segment for its frequency in the whole index took most of the time of a query that has few candidates.
     */
    private static LeafReaderContext getSample(IndexSearcher searcher)
    {
        LeafReaderContext sample = null;

        for(LeafReaderContext context : searcher.getIndexReader().leaves())
            if(sample == null || context.reader().maxDoc() > sample.reader().maxDoc())
                sample = context;

        return sample;
    }


    @Override
    public Weight createWeight(IndexSearcher searcher, ScoreMode scoreMode, float boost) throws IOException
    {
        return subquery.createWeight(searcher, scoreMode, boost);
    }


    @Override
    public boolean equals(Object other)
    {
        return sameClassAs(other) && equalsTo(getClass().cast(other));
    }


    private boolean equalsTo(SubstructureQuery other)
    {
        return field.equals(other.field) && query.equals(other.query) && searchMode.equals(other.searchMode)
                && chargeMode.equals(other.chargeMode) && isotopeMode.equals(other.isotopeMode)
                && radicalMode.equals(other.radicalMode) && stereoMode.equals(other.stereoMode)
                && aromaticityMode.equals(other.aromaticityMode) && tautomerMode.equals(other.tautomerMode)
                && iterationLimit == other.iterationLimit;
    }


    @Override
    public int hashCode()
    {
        int result = classHash();
        result = 31 * result + field.hashCode();
        result = 31 * result + query.hashCode();
        result = 3 * result + searchMode.hashCode();
        result = 3 * result + chargeMode.hashCode();
        result = 3 * result + isotopeMode.hashCode();
        result = 3 * result + radicalMode.hashCode();
        result = 3 * result + stereoMode.hashCode();
        result = 3 * result + aromaticityMode.hashCode();
        result = 3 * result + tautomerMode.hashCode();
        return result;
    }


    @Override
    public String toString(String field)
    {
        //TODO:
        return "SubstructureSearchQuery(...)";
    }


    /*
     * The kinds of atoms that a segment has for the classes of the atoms of a SMARTS pattern: their terms, by the
     * classes, with the numbers of the molecules that have them, added up for a class.
     */
    private static final class KindTerms
    {
        private final List<List<BytesRef>> terms;
        private final long[] frequencies;
        private final int docs;


        private KindTerms(int classCount, int docs)
        {
            this.terms = new ArrayList<List<BytesRef>>(classCount);
            this.frequencies = new long[classCount];
            this.docs = docs;

            for(int i = 0; i < classCount; i++)
                terms.add(new ArrayList<BytesRef>());
        }
    }


    class SingleSubstructureQuery extends Query
    {
        private final Query parentQuery;
        private final IAtomContainer tautomer;

        /* the features of the fingerprint: a molecule that matches has at least one of the bits of every feature */
        private final Features features;
        private final BinaryMolecule molecule;
        private final byte[] moleculeData;
        private final byte[] tautomerismData;
        private final boolean[] restH;

        /*
         * The pattern of a query that is a SMARTS pattern, and, by the kinds of atoms met in the index, the classes
         * of the atoms of the pattern that an atom of a kind can be matched with.
         */
        private final SmartsQuery smarts;
        private final Map<Integer, Long> kindClasses = new ConcurrentHashMap<Integer, Long>();

        /*
         * The features of the fingerprint of a query that has query bonds, bonds that stand for a few types, when
         * the subgraphs of the fingerprint go through such bonds with every type that they stand for; null for
         * another query. A molecule that has a query bond itself need not have them.
         */
        private final Features variedFeatures;

        /* the frequencies of the features of the fingerprint in the last sample segment that was asked about */
        private Object sampleKey = null;
        private int[] sampleFrequencies = null;


        /*
         * A query of one molecule: a tautomer, or, when its tautomerism is given, a molecule that stands for all its
         * tautomers.
         */
        SingleSubstructureQuery(IAtomContainer tautomer, Tautomerism tautomerism) throws CDKException, IOException
        {
            this.parentQuery = SubstructureQuery.this;
            this.tautomer = tautomer;
            this.smarts = null;

            this.moleculeData = BinaryMoleculeBuilder.asBytes(tautomer, searchMode == SearchMode.EXACT);
            this.tautomerismData = tautomerism != null ? tautomerism.asBytes() : null;

            boolean hasRestH = false;

            for(IAtom a : tautomer.atoms())
                if(Boolean.TRUE.equals(a.getProperty(CDKConstants.REST_H)))
                    hasRestH = true;

            if(hasRestH)
            {
                int restHSize = tautomer.getAtomCount();

                if(searchMode == SearchMode.EXACT)
                    for(IAtom a : tautomer.atoms())
                        if(a.getImplicitHydrogenCount() != null)
                            restHSize += a.getImplicitHydrogenCount();

                this.restH = new boolean[restHSize];

                for(int i = 0; i < tautomer.getAtomCount(); i++)
                    this.restH[i] = Boolean.TRUE.equals(tautomer.getAtom(i).getProperty(CDKConstants.REST_H));
            }
            else
            {
                this.restH = null;
            }

            this.molecule = new BinaryMolecule(moleculeData);
            this.features = IOCBFingerprint.getSubstructureFeatures(molecule, tautomerism);
            this.variedFeatures = getVariedFeatures(tautomerism);
        }


        /*
         * The features of the fingerprint of a query that is searched as a substructure and has query bonds, with
         * the types that the bonds stand for; null when there is no such bond, or no such feature.
         */
        private Features getVariedFeatures(Tautomerism tautomerism)
        {
            if(searchMode != SearchMode.SUBSTRUCTURE || tautomerism != null)
                return null;

            int[][] types = new int[molecule.getBondCount()][];
            boolean varied = false;

            for(int bond = 0; bond < types.length; bond++)
            {
                switch(molecule.getBondType(bond))
                {
                    case BondType.SINGLE_OR_DOUBLE:
                        types[bond] = new int[] { BondType.SINGLE, BondType.DOUBLE };
                        break;

                    case BondType.SINGLE_OR_AROMATIC:
                        types[bond] = new int[] { BondType.SINGLE, BondType.AROMATIC };
                        break;

                    case BondType.DOUBLE_OR_AROMATIC:
                        types[bond] = new int[] { BondType.DOUBLE, BondType.AROMATIC };
                        break;

                    case BondType.ANY:
                        types[bond] = new int[] { BondType.SINGLE, BondType.DOUBLE, BondType.TRIPLE,
                                BondType.QUADRUPLE, BondType.QUINTUPLE, BondType.SEXTUPLE, BondType.AROMATIC };
                        break;

                    default:
                        continue;
                }

                varied = true;
            }

            if(!varied)
                return null;

            Features result = IOCBFingerprint.getSubstructureFeatures(molecule, new int[0][], types);

            return result.bits.length > 0 ? result : null;
        }


        /*
         * A query of a SMARTS pattern: the molecule is the skeleton of the pattern, whose fingerprint has what every
         * molecule matching the pattern has.
         */
        SingleSubstructureQuery(SmartsQuery smarts) throws CDKException
        {
            this.parentQuery = SubstructureQuery.this;
            this.tautomer = smarts.getSkeleton();
            this.smarts = smarts;

            this.moleculeData = smarts.getMolecule();
            this.tautomerismData = null;
            this.restH = null;
            this.variedFeatures = null;

            this.molecule = new BinaryMolecule(moleculeData);

            /* the atoms and the bonds of the skeleton that can be a few things, with what they can be */
            int[][] elements = new int[molecule.getAtomCount()][];
            int[][] types = new int[molecule.getBondCount()][];

            for(int atom = 0; atom < smarts.getAtomCount(); atom++)
                elements[atom] = smarts.getAtomElements(atom);

            for(int bond = 0; bond < smarts.getBondCount(); bond++)
                types[bond] = smarts.getBondTypes(bond);

            Features own = IOCBFingerprint.getSubstructureFeatures(molecule, elements, types);
            List<int[]> bits = new ArrayList<int[]>(Arrays.asList(own.bits));
            List<int[]> atoms = new ArrayList<int[]>(Arrays.asList(own.atoms));

            /*
             * A molecule matching the pattern holds the recursive environments that the atoms of the pattern ask
             * for, so it has the features of their skeletons as well, which count for the atoms that ask for them.
             * Of the environments of which a molecule holds one, it has a feature of one: such a feature is made of
             * a feature of each, the one that covers the most atoms of its environment.
             */
            for(List<SmartsQuery.Environment> group : smarts.getEnvironments())
            {
                List<Integer> alternatives = new ArrayList<Integer>();
                boolean usable = true;

                for(SmartsQuery.Environment environment : group)
                {
                    Features features = IOCBFingerprint.getSubstructureFeatures(
                            new BinaryMolecule(environment.molecule), environment.elements, environment.types);

                    int best = -1;

                    for(int i = 0; i < features.bits.length; i++)
                    {
                        if(group.size() == 1)
                        {
                            bits.add(features.bits[i]);
                            atoms.add(new int[] { environment.atom });
                        }
                        else if(best == -1 || features.atoms[i].length > features.atoms[best].length)
                        {
                            best = i;
                        }
                    }

                    if(best == -1)
                        usable = false;
                    else
                        for(int bit : features.bits[best])
                            if(!alternatives.contains(bit))
                                alternatives.add(bit);
                }

                if(group.size() > 1 && usable)
                {
                    bits.add(alternatives.stream().mapToInt(Integer::intValue).toArray());
                    atoms.add(new int[] { group.get(0).atom });
                }
            }

            this.features = new Features(bits.toArray(new int[0][]), atoms.toArray(new int[0][]));
        }


        /*
         * The frequencies of the features of the fingerprint in a sample segment, in the order in which the
         * fingerprint gives them; a feature of several bits has no more molecules than its bits have together. The
         * last ones are kept: a query is estimated for the planner of the database, then perhaps probed, and then
         * searched, all in the same segments mostly.
         */
        synchronized int[] getSampleFrequencies(LeafReaderContext sample) throws IOException
        {
            IndexReader.CacheHelper helper = sample.reader().getCoreCacheHelper();
            Object key = helper != null ? helper.getKey() : null;

            if(sampleFrequencies != null && key != null && key == sampleKey)
                return sampleFrequencies;

            sampleFrequencies = getSampleFrequencies(sample, features);
            sampleKey = key;

            return sampleFrequencies;
        }


        /* the frequencies of the given features in a sample segment */
        private int[] getSampleFrequencies(LeafReaderContext sample, Features features) throws IOException
        {
            int[] frequencies = new int[features.bits.length];
            Terms terms = sample.reader().terms(field);

            if(terms != null)
            {
                FingerprintBitMapping mapping = new FingerprintBitMapping();
                TermsEnum termsEnum = terms.iterator();
                int limit = sample.reader().maxDoc();

                for(int index = 0; index < features.bits.length; index++)
                {
                    long frequency = 0;

                    for(int bit : features.bits[index])
                        if(termsEnum.seekExact(new BytesRef(mapping.bitAsString(bit))))
                            frequency += termsEnum.docFreq();

                    frequencies[index] = (int) Math.min(frequency, limit);
                }
            }

            return frequencies;
        }


        /*
         * Finds, for the classes of the atoms of the SMARTS pattern, the kinds of atoms of a segment that an atom of
         * a class can be matched with. A segment is asked only when every molecule of it has the kinds of its atoms
         * (those indexed by an older version have none); null is returned otherwise, and for a pattern that has no
         * class.
         */
        KindTerms findKindTerms(LeafReaderContext context) throws IOException
        {
            int classCount = smarts.getClassCount();

            if(classCount == 0)
                return null;

            Terms kinds = context.reader().terms(Settings.atomKindFieldName);
            Terms bits = context.reader().terms(field);

            if(kinds == null || bits == null || kinds.getDocCount() <= 0 || kinds.getDocCount() != bits.getDocCount())
                return null;

            KindTerms result = new KindTerms(classCount, kinds.getDocCount());
            TermsEnum termsEnum = kinds.iterator();
            SmartsQuery.Facts facts = new SmartsQuery.Facts();

            for(BytesRef term = termsEnum.next(); term != null; term = termsEnum.next())
            {
                if(term.length != FingerprintBitMapping.length)
                    continue;

                int kind = FingerprintBitMapping.read(term.bytes, term.offset);

                if(AtomKinds.isMark(kind))
                    continue;

                Long classes = kindClasses.get(kind);

                if(classes == null)
                {
                    AtomKinds.read(kind, facts);
                    classes = smarts.getClasses(facts, !AtomKinds.isUnknown(kind));
                    kindClasses.put(kind, classes);
                }

                for(int i = 0; i < classCount; i++)
                {
                    if((classes >> i & 1) != 0)
                    {
                        result.terms.get(i).add(BytesRef.deepCopyOf(term));
                        result.frequencies[i] += termsEnum.docFreq();
                    }
                }
            }

            return result;
        }


        /*
         * Estimates the fraction of the molecules of an index that the query finds, by its candidates.
         *
         * The candidates are selected in the segments as a search selects them, from the largest segment, and are
         * counted. Reading them costs as much as reading the molecules that have the rarest of the selecting
         * features, so the given cost says how many such molecules may be read: a segment that has more of them is
         * read only in a few parts spread over it, in which there are about so many of them, and the segments after
         * it are not read at all. A query that has few candidates is thus counted in the whole index, as a search of
         * it reads little more. Then some of the candidates, spread evenly among those counted, are matched with
         * the query, and the candidates are taken to match as often as these do; when few of them match, more
         * candidates are matched, as a query whose candidates seldom match would be taken to find nothing. A query
         * none of whose matched candidates matches is taken to find half a molecule among so many candidates; an
         * exact search, which finds the records of one molecule however many candidates it has, half a molecule
         * among all of them.
         *
         * The estimate of a query counted in a part of the index is no more than the given bound, which was taken
         * from a sample of the index as well; a query counted in the whole index needs no bound.
         */
        double estimate(IndexSearcher searcher, long cost, double bound) throws IOException
        {
            SingleSubstructureWeight weight = new SingleSubstructureWeight(searcher, ScoreMode.COMPLETE_NO_SCORES, 1);

            List<LeafReaderContext> leaves = new ArrayList<LeafReaderContext>(searcher.getIndexReader().leaves());
            leaves.sort(Comparator.comparingInt((LeafReaderContext leaf) -> leaf.reader().maxDoc()).reversed());

            List<LeafReaderContext> read = new ArrayList<LeafReaderContext>();
            List<int[]> candidates = new ArrayList<int[]>();
            List<Integer> counts = new ArrayList<Integer>();
            boolean whole = true;
            double molecules = 0;
            long total = 0;

            for(LeafReaderContext leaf : leaves)
            {
                int limit = leaf.reader().maxDoc();

                if(limit == 0)
                    continue;

                if(cost <= 0)
                {
                    whole = false;
                    break;
                }

                DocIdSetIterator iterator = weight.getCandidates(leaf);
                int parts = 1;
                int size = limit;

                if(iterator != null)
                {
                    long needed = Math.max(iterator.cost(), 1);

                    if(needed > cost)
                    {
                        parts = estimateParts;
                        size = (int) Math.max(limit * (double) cost / needed / parts, 1);
                        whole = false;
                    }

                    cost -= Math.min(needed, cost);
                }

                Bits live = leaf.reader().getLiveDocs();
                int[] docs = new int[16];
                int count = 0;
                int doc = -1;

                for(int part = 0; part < parts && iterator != null && doc != DocIdSetIterator.NO_MORE_DOCS; part++)
                {
                    int begin = (int) ((long) limit * part / parts);
                    int end = Math.min(begin + size, limit);

                    if(doc < begin)
                        doc = iterator.advance(begin);

                    for(; doc < end; doc = iterator.nextDoc())
                    {
                        if(live != null && !live.get(doc))
                            continue;

                        if(count == docs.length)
                            docs = Arrays.copyOf(docs, 2 * count);

                        docs[count++] = doc;
                    }
                }

                /* of the molecules that were read, so many are not deleted as of the whole segment */
                molecules += Math.min((double) size * parts, limit) * leaf.reader().numDocs() / limit;
                total += count;

                read.add(leaf);
                candidates.add(docs);
                counts.add(count);
            }

            if(molecules <= 0)
                return 0;

            int[] matches = null;

            for(int number : estimateMatches)
                if(matches == null || matches[1] < estimateFewFound && matches[0] < total)
                    matches = match(weight, read, candidates, counts, total, number);

            double found = 0.5;

            if(matches[1] > 0)
                found = total * (double) matches[1] / matches[0];
            else if(matches[0] > 0 && searchMode != SearchMode.EXACT)
                found = total * 0.5 / matches[0];

            double fraction = found / molecules;

            return whole ? Math.min(fraction, 1) : Math.min(fraction, bound);
        }


        /*
         * Matches so many of the given candidates of the given segments with the query, spread evenly among them;
         * returns how many of them were matched and how many of those match.
         */
        private int[] match(SingleSubstructureWeight weight, List<LeafReaderContext> segments, List<int[]> candidates,
                List<Integer> counts, long total, int number) throws IOException
        {
            long step = Math.max((total + number - 1) / number, 1);
            long limit = iterationLimit > 0 ? Math.min(iterationLimit, estimateIterations) : estimateIterations;
            long index = 0;
            int matched = 0;
            int found = 0;

            for(int i = 0; i < segments.size(); i++)
            {
                SingleSubstructureWeight.SingleSubstructureScorer scorer = null;

                for(int j = 0; j < counts.get(i); j++)
                {
                    if(index++ % step != step / 2)
                        continue;

                    if(scorer == null)
                        scorer = weight.new SingleSubstructureScorer(segments.get(i), DocIdSetIterator.empty());

                    matched++;

                    if(scorer.isValid(candidates.get(i)[j], limit))
                        found++;
                }
            }

            return new int[] { matched, found };
        }


        @Override
        public Weight createWeight(IndexSearcher searcher, ScoreMode scoreMode, float boost) throws IOException
        {
            return new SingleSubstructureWeight(searcher, scoreMode, boost);
        }


        @Override
        public boolean equals(Object other)
        {
            return sameClassAs(other) && equalsTo(getClass().cast(other));
        }


        private boolean equalsTo(SingleSubstructureQuery other)
        {
            return parentQuery.equals(other.parentQuery) && tautomer.equals(other.tautomer);
        }


        @Override
        public int hashCode()
        {
            int result = classHash();
            result = 31 * result + parentQuery.hashCode();
            result = 31 * result + tautomer.hashCode();
            return result;
        }


        @Override
        public String toString(String field)
        {
            //TODO:
            return "SubstructureSearchQuery.SingleSubstructureQuery(...)";
        }


        class SingleSubstructureWeight extends Weight
        {
            /* gives all molecules for a query that has no fingerprint bit, which no bit screens */
            private final Weight allWeight;

            /*
             * The terms of the bits of the features of the fingerprint, from the rarest feature, and the atoms of the
             * query each of the features covers; and the same of the features of a query with query bonds that go
             * through such bonds.
             */
            private final BytesRef[][] terms;
            private final int[][] atoms;
            private final BytesRef[][] variedTerms;
            private final int[][] variedAtoms;


            public SingleSubstructureWeight(IndexSearcher searcher, ScoreMode scoreMode, float boost) throws IOException
            {
                super(SubstructureQuery.this);

                /* a pattern may have nothing to select its candidates by in a segment that keeps no kinds of atoms */
                this.allWeight = features.bits.length == 0 || smarts != null ? new FieldExistsQuery(field)
                        .createWeight(searcher, ScoreMode.COMPLETE_NO_SCORES, boost) : null;

                LeafReaderContext sample = getSample(searcher);

                if(variedFeatures != null)
                {
                    int[] order = getOrder(variedFeatures,
                            sample != null ? getSampleFrequencies(sample, variedFeatures) : null);

                    this.variedTerms = getTerms(variedFeatures, order);
                    this.variedAtoms = getAtoms(variedFeatures, order);
                }
                else
                {
                    this.variedTerms = null;
                    this.variedAtoms = null;
                }

                if(features.bits.length == 0)
                {
                    this.terms = null;
                    this.atoms = null;
                    return;
                }

                int[] order = getOrder(features, sample != null ? getSampleFrequencies(sample) : null);

                this.terms = getTerms(features, order);
                this.atoms = getAtoms(features, order);
            }


            /*
             * The order of features by their frequencies in the sample segment, from the rarest one, which decides
             * only how well the selected features screen, not what is found.
             */
            private int[] getOrder(Features features, int[] frequencies)
            {
                int size = features.bits.length;
                Integer[] order = new Integer[size];

                for(int i = 0; i < size; i++)
                    order[i] = i;

                if(frequencies != null)
                    Arrays.sort(order, Comparator.comparingInt(i -> frequencies[i]));

                return Arrays.stream(order).mapToInt(Integer::intValue).toArray();
            }


            /* the terms of the bits of features, in an order of the features */
            private BytesRef[][] getTerms(Features features, int[] order)
            {
                FingerprintBitMapping mapping = new FingerprintBitMapping();
                BytesRef[][] result = new BytesRef[order.length][];

                for(int i = 0; i < order.length; i++)
                {
                    int[] bits = features.bits[order[i]];

                    result[i] = new BytesRef[bits.length];

                    for(int j = 0; j < bits.length; j++)
                        result[i][j] = new BytesRef(mapping.bitAsString(bits[j]));
                }

                return result;
            }


            /* the atoms of the query that features cover, in an order of the features */
            private int[][] getAtoms(Features features, int[] order)
            {
                int[][] result = new int[order.length][];

                for(int i = 0; i < order.length; i++)
                    result[i] = features.atoms[order[i]];

                return result;
            }


            @Override
            public ScorerSupplier scorerSupplier(LeafReaderContext context) throws IOException
            {
                DocIdSetIterator candidates = getCandidates(context);

                if(candidates == null)
                    return null;

                return new DefaultScorerSupplier(new SingleSubstructureScorer(context, candidates));
            }


            /* gives the molecules of a segment that can match the query, by what the segment keeps of them */
            DocIdSetIterator getCandidates(LeafReaderContext context) throws IOException
            {
                TermsEnum marks = variedTerms != null ? getMarks(context) : null;

                if(smarts != null)
                    return selectPatternCandidates(context);

                if(marks != null)
                    return selectVariedCandidates(context, marks);

                if(allWeight != null)
                {
                    Scorer scorer = allWeight.scorer(context);
                    return scorer != null ? scorer.iterator() : null;
                }

                return selectCandidates(context);
            }


            @Override
            public boolean isCacheable(LeafReaderContext context)
            {
                return false;
            }


            @Override
            public Explanation explain(LeafReaderContext context, int doc) throws IOException
            {
                Scorer scorer = scorer(context);

                if(scorer != null && doc == scorer.iterator().advance(doc))
                    return Explanation.match(scorer.score(), "match");

                return Explanation.noMatch("no match");
            }


            /*
             * Gives the molecules of a segment that have the selected features of the fingerprint: the rarest
             * features that together cover every atom of the query enough times. A molecule matching the query has a
             * bit of every feature of the fingerprint, so a segment in which no bit of a selected feature is found
             * has no such molecule. Only the selected features are looked up in the segment.
             */
            private DocIdSetIterator selectCandidates(LeafReaderContext context) throws IOException
            {
                List<DocIdSetIterator> selected = new ArrayList<DocIdSetIterator>();

                if(!selectFeatures(context, selected, terms, atoms) || selected.isEmpty())
                    return null;

                return selected.size() == 1 ? selected.get(0) : ConjunctionUtils.intersectIterators(selected);
            }


            /*
             * Gives the molecules of a segment that can match a query with query bonds, in a segment whose molecules
             * have their marks: those that have the selected features of the fingerprint that go through the query
             * bonds, with the bonds of the types that they stand for, and, of the molecules that have a query bond
             * themselves, which a query bond matches as it is, those that have the selected features that do not go
             * through such bonds.
             */
            private DocIdSetIterator selectVariedCandidates(LeafReaderContext context, TermsEnum marks)
                    throws IOException
            {
                FingerprintBitMapping mapping = new FingerprintBitMapping();
                List<DocIdSetIterator> parts = new ArrayList<DocIdSetIterator>();
                List<DocIdSetIterator> selected = new ArrayList<DocIdSetIterator>();

                if(selectFeatures(context, selected, variedTerms, variedAtoms) && !selected.isEmpty())
                    parts.add(selected.size() == 1 ? selected.get(0) : ConjunctionUtils.intersectIterators(selected));

                if(marks.seekExact(new BytesRef(mapping.bitAsString(AtomKinds.getQueryBondMark()))))
                {
                    selected = new ArrayList<DocIdSetIterator>();
                    selected.add(marks.postings(null, PostingsEnum.NONE));

                    if(terms == null || selectFeatures(context, selected, terms, atoms))
                        parts.add(selected.size() == 1 ? selected.get(0)
                                : ConjunctionUtils.intersectIterators(selected));
                }

                if(parts.isEmpty())
                    return null;

                return parts.size() == 1 ? parts.get(0) : new UnionIterator(parts);
            }


            /*
             * Gives the terms of the field of the kinds of atoms of a segment in which every molecule that has the
             * kinds of its atoms has its marks, and every molecule with a fingerprint has the kinds (the molecules
             * indexed by an older version have no kinds, or no marks); null for another segment.
             */
            private TermsEnum getMarks(LeafReaderContext context) throws IOException
            {
                Terms kinds = context.reader().terms(Settings.atomKindFieldName);
                Terms bits = context.reader().terms(field);

                if(kinds == null || bits == null || kinds.getDocCount() <= 0
                        || kinds.getDocCount() != bits.getDocCount())
                    return null;

                FingerprintBitMapping mapping = new FingerprintBitMapping();
                TermsEnum termsEnum = kinds.iterator();

                if(!termsEnum.seekExact(new BytesRef(mapping.bitAsString(AtomKinds.getMark())))
                        || termsEnum.docFreq() != kinds.getDocCount())
                    return null;

                return termsEnum;
            }


            /*
             * Gives the molecules of a segment that can match a SMARTS pattern: those that have the selected features
             * of the fingerprint of its skeleton and, where the segment keeps the kinds of the atoms of its
             * molecules, atoms of the kinds that the atoms of the pattern can be matched with.
             */
            private DocIdSetIterator selectPatternCandidates(LeafReaderContext context) throws IOException
            {
                List<DocIdSetIterator> selected = new ArrayList<DocIdSetIterator>();

                if(terms != null && !selectFeatures(context, selected, terms, atoms))
                    return null;

                if(!selectKinds(context, selected))
                    return null;

                if(!selectStereo(context, selected))
                    return null;

                if(selected.isEmpty())
                {
                    Scorer scorer = allWeight.scorer(context);
                    return scorer != null ? scorer.iterator() : null;
                }

                return selected.size() == 1 ? selected.get(0) : ConjunctionUtils.intersectIterators(selected);
            }


            /*
             * Selects, for the classes of the atoms of a SMARTS pattern, the molecules of a segment that have an atom
             * of a kind that an atom of the class can be matched with; returns false when a class has no such kind in
             * the segment, which has no molecule matching the pattern then. A class is used only when reading its
             * kinds is taken to cost less than matching the molecules that it leaves out: the kinds of a class may
             * be many, and a molecule that has none of them is refused by the matcher at once.
             */
            private boolean selectKinds(LeafReaderContext context, List<DocIdSetIterator> selected) throws IOException
            {
                final double matchCost = 500;
                final double advanceCost = 30;
                final double fillCost = 5;

                KindTerms found = findKindTerms(context);

                if(found == null)
                    return true;

                int classCount = found.frequencies.length;
                int docs = found.docs;
                long lead = docs;

                for(DocIdSetIterator iterator : selected)
                    lead = Math.min(lead, iterator.cost());

                List<List<BytesRef>> classTerms = found.terms;
                long[] frequencies = found.frequencies;

                TermsEnum termsEnum = context.reader().terms(Settings.atomKindFieldName).iterator();

                for(int i = 0; i < classCount; i++)
                {
                    int count = classTerms.get(i).size();

                    if(count == 0)
                        return false;

                    /* the molecules that have a kind of the class are as many as have each of the kinds, at most */
                    double left = 1 - Math.min(1.0, frequencies[i] / (double) docs);
                    double union = lead * advanceCost * count;
                    double filled = frequencies[i] * fillCost + 2.0 * lead;

                    if(Math.min(union, filled) >= lead * left * matchCost)
                        continue;

                    List<DocIdSetIterator> alternatives = new ArrayList<DocIdSetIterator>(count);

                    for(BytesRef term : classTerms.get(i))
                        if(termsEnum.seekExact(term))
                            alternatives.add(termsEnum.postings(null, PostingsEnum.NONE));

                    if(alternatives.size() == 1)
                    {
                        selected.add(alternatives.get(0));
                    }
                    else if(union <= filled)
                    {
                        selected.add(new UnionIterator(alternatives));
                    }
                    else
                    {
                        FixedBitSet set = new FixedBitSet(context.reader().maxDoc());

                        for(DocIdSetIterator iterator : alternatives)
                            set.or(iterator);

                        selected.add(new BitSetIterator(set, set.cardinality()));
                    }
                }

                return true;
            }


            /*
             * Selects, for a SMARTS pattern with atoms or bonds that only an atom or a bond with a configuration
             * matches, the molecules of a segment that are marked to have so many of them; returns false when the
             * segment has no such molecule. A segment is asked only when its molecules have their marks.
             */
            private boolean selectStereo(LeafReaderContext context, List<DocIdSetIterator> selected) throws IOException
            {
                int atoms = smarts.getConfiguredAtomCount();
                int bonds = smarts.getConfiguredBondCount();

                if(atoms == 0 && bonds == 0)
                    return true;

                FingerprintBitMapping mapping = new FingerprintBitMapping();
                TermsEnum termsEnum = getMarks(context);

                if(termsEnum == null)
                    return true;

                if(atoms > 0)
                {
                    if(!termsEnum.seekExact(new BytesRef(mapping.bitAsString(AtomKinds.getStereoAtomMark(atoms)))))
                        return false;

                    selected.add(termsEnum.postings(null, PostingsEnum.NONE));
                }

                if(bonds > 0)
                {
                    if(!termsEnum.seekExact(new BytesRef(mapping.bitAsString(AtomKinds.getStereoBondMark(bonds)))))
                        return false;

                    selected.add(termsEnum.postings(null, PostingsEnum.NONE));
                }

                return true;
            }


            /*
             * Selects the molecules of a segment that have the selected features of the given ones (their terms,
             * from the rarest feature, and the atoms of the query that they cover); returns false when the segment
             * has no molecule that has them all.
             */
            private boolean selectFeatures(LeafReaderContext context, List<DocIdSetIterator> selected,
                    BytesRef[][] terms, int[][] atoms) throws IOException
            {
                final int maxSize = 32;
                final int atomCoverage = 2;

                Terms segmentTerms = context.reader().terms(field);

                if(segmentTerms == null)
                    return false;

                TermsEnum termsEnum = segmentTerms.iterator();
                int[] coverage = new int[molecule.getAtomCount()];
                int uncovered = molecule.getAtomCount();

                for(int i = 0; i < terms.length; i++)
                {
                    if(uncovered <= 0 || selected.size() >= maxSize)
                        break;

                    boolean found = false;

                    for(int a : atoms[i])
                        if(coverage[a] < atomCoverage)
                            found = true;

                    if(!found)
                        continue;

                    List<DocIdSetIterator> alternatives = new ArrayList<DocIdSetIterator>(terms[i].length);

                    for(BytesRef term : terms[i])
                        if(termsEnum.seekExact(term))
                            alternatives.add(termsEnum.postings(null, PostingsEnum.NONE));

                    if(alternatives.isEmpty())
                        return false;

                    for(int a : atoms[i])
                    {
                        if(coverage[a] < atomCoverage)
                        {
                            coverage[a]++;

                            if(coverage[a] == atomCoverage)
                                uncovered--;
                        }
                    }

                    selected.add(alternatives.size() == 1 ? alternatives.get(0) : new UnionIterator(alternatives));
                }

                return true;
            }


            class SingleSubstructureScorer extends Scorer
            {
                private int docID = -1;
                private float score = 0;
                private final DocIdSetIterator candidates;
                private final BinaryDocValues molDocValue;
                private final NativeIsomorphism isomorphism;
                private TwoPhaseIterator twoPhaseIterator = null;


                protected SingleSubstructureScorer(LeafReaderContext context, DocIdSetIterator candidates)
                        throws IOException
                {
                    this.candidates = candidates;
                    this.molDocValue = DocValues.getBinary(context.reader(), field);

                    this.isomorphism = smarts != null ? new NativeIsomorphism(smarts)
                            : new NativeIsomorphism(moleculeData, restH, tautomerismData, searchMode, chargeMode,
                                    isotopeMode, radicalMode, stereoMode);
                }


                @Override
                public int docID()
                {
                    return candidates.docID();
                }


                @Override
                public float getMaxScore(int upTo) throws IOException
                {
                    return 1.0f;
                }


                @Override
                public float score() throws IOException
                {
                    return score;
                }


                boolean isValid() throws IOException
                {
                    return isValid(docID, iterationLimit);
                }


                /*
                 * Matches a molecule of the segment with the query; the molecules are to be given in their order. A
                 * molecule that the limit of the iterations does not let decide is taken to match.
                 */
                boolean isValid(int molecule, long limit) throws IOException
                {
                    if(!molDocValue.advanceExact(molecule))
                        return false;

                    BytesRef ref = molDocValue.binaryValue();
                    byte[] target = Arrays.copyOfRange(ref.bytes, ref.offset, ref.offset + ref.length);

                    try
                    {
                        score = isomorphism.match(target, limit);

                        if(score == Float.NEGATIVE_INFINITY)
                            throw new RuntimeException();

                        if(score == 0)
                            score = Float.MIN_VALUE;
                    }
                    catch(IterationLimitExceededException e)
                    {
                        score = 0.0f;
                    }

                    return !Float.isNaN(score);
                }


                /*
                 * The fingerprint screen gives the candidates, which the expensive verification checks as the second
                 * phase, so that the searcher tests whether a candidate is deleted before it is verified.
                 */
                @Override
                public TwoPhaseIterator twoPhaseIterator()
                {
                    if(twoPhaseIterator == null)
                    {
                        DocIdSetIterator approximation = candidates;

                        twoPhaseIterator = new TwoPhaseIterator(approximation)
                        {
                            @Override
                            public boolean matches() throws IOException
                            {
                                docID = approximation.docID();
                                return isValid();
                            }


                            @Override
                            public float matchCost()
                            {
                                return 1000;
                            }
                        };
                    }

                    return twoPhaseIterator;
                }


                @Override
                public DocIdSetIterator iterator()
                {
                    return TwoPhaseIterator.asDocIdSetIterator(twoPhaseIterator());
                }
            }
        }


        @Override
        public void visit(QueryVisitor visitor)
        {
        }
    }


    @Override
    public void visit(QueryVisitor visitor)
    {
        subquery.visit(visitor);
    }


    /*
     * The documents that a few iterators have together: those that have any of the bits of a feature.
     */
    private static final class UnionIterator extends DocIdSetIterator
    {
        private final DocIdSetIterator[] iterators;
        private final long cost;
        private int doc = -1;


        private UnionIterator(List<DocIdSetIterator> iterators)
        {
            this.iterators = iterators.toArray(new DocIdSetIterator[0]);

            long cost = 0;

            for(DocIdSetIterator iterator : iterators)
                cost += iterator.cost();

            this.cost = cost;
        }


        @Override
        public int docID()
        {
            return doc;
        }


        @Override
        public int nextDoc() throws IOException
        {
            return advance(doc + 1);
        }


        @Override
        public int advance(int target) throws IOException
        {
            int least = NO_MORE_DOCS;

            for(DocIdSetIterator iterator : iterators)
            {
                int current = iterator.docID();

                if(current < target)
                    current = iterator.advance(target);

                if(current < least)
                    least = current;
            }

            return doc = least;
        }


        @Override
        public long cost()
        {
            return cost;
        }
    }
}
