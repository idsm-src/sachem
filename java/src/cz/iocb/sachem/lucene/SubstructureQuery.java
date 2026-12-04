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
         * say how a molecule of a query is taken do not apply to it; its tautomers cannot be made at all.
         */
        if(searchMode == SearchMode.SMARTS)
        {
            if(tautomerMode != TautomerMode.IGNORE)
                throw new CDKException("the tautomers of a SMARTS pattern cannot be searched");

            SmartsQuery smarts = new SmartsQuery(query);

            if(stereoMode == StereoMode.STRICT && smarts.hasStereo())
                throw new CDKException("the stereo of a SMARTS pattern is not supported");

            SingleSubstructureQuery single = new SingleSubstructureQuery(smarts);

            this.name = "";
            this.singles = new ArrayList<SingleSubstructureQuery>(1);
            this.singles.add(single);
            this.subquery = single;
            return;
        }

        /* a substructure search can search the tautomers of a molecule at once, as one molecule */
        QueryMolecule queryMolecules = MoleculeCreator.translateQuery(query, chargeMode, isotopeMode, radicalMode,
                stereoMode, aromaticityMode, tautomerMode, searchMode == SearchMode.SUBSTRUCTURE);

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
     * Estimates the fraction of the molecules of an index that the query finds. No more molecules match a query than
     * have the rarest of its fingerprint features, whose frequency is taken from the largest segment, as a sample of
     * the index; the molecules that a query is searched as are counted together.
     */
    public double estimate(IndexSearcher searcher) throws IOException
    {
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

            if(least == Long.MAX_VALUE)
                return 1;

            fraction += least / (double) sample.reader().maxDoc();
        }

        return Math.min(fraction, 1);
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

            sampleKey = key;
            sampleFrequencies = frequencies;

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
             * query each of the features covers.
             */
            private final BytesRef[][] terms;
            private final int[][] atoms;


            public SingleSubstructureWeight(IndexSearcher searcher, ScoreMode scoreMode, float boost) throws IOException
            {
                super(SubstructureQuery.this);

                /* a pattern may have nothing to select its candidates by in a segment that keeps no kinds of atoms */
                this.allWeight = features.bits.length == 0 || smarts != null ? new FieldExistsQuery(field)
                        .createWeight(searcher, ScoreMode.COMPLETE_NO_SCORES, boost) : null;

                if(features.bits.length == 0)
                {
                    this.terms = null;
                    this.atoms = null;
                    return;
                }

                int size = features.bits.length;
                Integer[] order = new Integer[size];

                /* the features are ordered by their frequencies in the sample segment, which decides only how well
                   the selected features screen, not what is found */
                LeafReaderContext sample = getSample(searcher);
                int[] frequencies = sample != null ? getSampleFrequencies(sample) : new int[size];

                for(int i = 0; i < size; i++)
                    order[i] = i;

                Arrays.sort(order, Comparator.comparingInt(i -> frequencies[i]));

                FingerprintBitMapping mapping = new FingerprintBitMapping();

                this.terms = new BytesRef[size][];
                this.atoms = new int[size][];

                for(int i = 0; i < size; i++)
                {
                    int[] bits = features.bits[order[i]];

                    this.terms[i] = new BytesRef[bits.length];
                    this.atoms[i] = features.atoms[order[i]];

                    for(int j = 0; j < bits.length; j++)
                        this.terms[i][j] = new BytesRef(mapping.bitAsString(bits[j]));
                }
            }


            @Override
            public ScorerSupplier scorerSupplier(LeafReaderContext context) throws IOException
            {
                DocIdSetIterator candidates;

                if(smarts != null)
                {
                    candidates = selectPatternCandidates(context);
                }
                else if(allWeight != null)
                {
                    Scorer scorer = allWeight.scorer(context);
                    candidates = scorer != null ? scorer.iterator() : null;
                }
                else
                {
                    candidates = selectCandidates(context);
                }

                if(candidates == null)
                    return null;

                return new DefaultScorerSupplier(new SingleSubstructureScorer(context, candidates));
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

                if(!selectFeatures(context, selected) || selected.isEmpty())
                    return null;

                return selected.size() == 1 ? selected.get(0) : ConjunctionUtils.intersectIterators(selected);
            }


            /*
             * Gives the molecules of a segment that can match a SMARTS pattern: those that have the selected features
             * of the fingerprint of its skeleton and, where the segment keeps the kinds of the atoms of its
             * molecules, atoms of the kinds that the atoms of the pattern can be matched with.
             */
            private DocIdSetIterator selectPatternCandidates(LeafReaderContext context) throws IOException
            {
                List<DocIdSetIterator> selected = new ArrayList<DocIdSetIterator>();

                if(terms != null && !selectFeatures(context, selected))
                    return null;

                if(!selectKinds(context, selected))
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
             * Selects the molecules of a segment that have the selected features of the fingerprint; returns false
             * when the segment has no molecule that has them all.
             */
            private boolean selectFeatures(LeafReaderContext context, List<DocIdSetIterator> selected)
                    throws IOException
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
                    molDocValue.advanceExact(docID);
                    BytesRef ref = molDocValue.binaryValue();
                    byte[] target = Arrays.copyOfRange(ref.bytes, ref.offset, ref.offset + ref.length);

                    try
                    {
                        score = isomorphism.match(target, iterationLimit);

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
