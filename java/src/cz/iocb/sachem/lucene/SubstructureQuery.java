package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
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
import org.apache.lucene.util.BytesRef;
import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import cz.iocb.sachem.fingerprint.IOCBFingerprint;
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
import cz.iocb.sachem.molecule.StereoMode;
import cz.iocb.sachem.molecule.TautomerMode;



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

        QueryMolecule queryMolecules = MoleculeCreator.translateQuery(query, chargeMode, isotopeMode, radicalMode,
                stereoMode, aromaticityMode, tautomerMode);

        this.name = queryMolecules.name;

        ArrayList<Query> subqueries = new ArrayList<Query>(queryMolecules.tautomers.size());
        this.singles = new ArrayList<SingleSubstructureQuery>(queryMolecules.tautomers.size());

        for(IAtomContainer molecule : queryMolecules.tautomers)
        {
            SingleSubstructureQuery single = new SingleSubstructureQuery(molecule);

            subqueries.add(single);
            singles.add(single);
        }

        this.subquery = new DisjunctionMaxQuery(subqueries, 0);
    }


    /*
     * Estimates the fraction of the molecules of an index that the query finds. No more molecules match a query than
     * have the rarest of its fingerprint bits, whose frequency is taken from the largest segment, as a sample of the
     * index; the tautomers of a query are counted together.
     */
    public double estimate(IndexSearcher searcher) throws IOException
    {
        LeafReaderContext sample = getSample(searcher);

        if(sample == null)
            return 0;

        double fraction = 0;

        for(SingleSubstructureQuery single : singles)
        {
            if(single.fp.isEmpty())
                return 1;

            int least = Integer.MAX_VALUE;

            for(int frequency : single.getSampleFrequencies(sample))
                least = Math.min(least, frequency);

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


    class SingleSubstructureQuery extends Query
    {
        private final Query parentQuery;
        private final IAtomContainer tautomer;

        private final Set<Integer> fp;
        private final Map<Integer, Set<Integer>> info;
        private final BinaryMolecule molecule;
        private final byte[] moleculeData;
        private final boolean[] restH;

        /* the frequencies of the bits of the fingerprint in the last sample segment that was asked about */
        private Object sampleKey = null;
        private int[] sampleFrequencies = null;


        SingleSubstructureQuery(IAtomContainer tautomer) throws CDKException, IOException
        {
            this.parentQuery = SubstructureQuery.this;
            this.tautomer = tautomer;

            this.moleculeData = BinaryMoleculeBuilder.asBytes(tautomer, searchMode == SearchMode.EXACT);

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
            this.info = new HashMap<Integer, Set<Integer>>();
            this.fp = IOCBFingerprint.getSubstructureFingerprint(molecule, info);
        }


        /*
         * The frequencies of the bits of the fingerprint in a sample segment, in the order in which the fingerprint
         * gives its bits. The last ones are kept: a query is estimated for the planner of the database, then perhaps
         * probed, and then searched, all in the same segments mostly.
         */
        synchronized int[] getSampleFrequencies(LeafReaderContext sample) throws IOException
        {
            IndexReader.CacheHelper helper = sample.reader().getCoreCacheHelper();
            Object key = helper != null ? helper.getKey() : null;

            if(sampleFrequencies != null && key != null && key == sampleKey)
                return sampleFrequencies;

            int[] frequencies = new int[fp.size()];
            Terms terms = sample.reader().terms(field);

            if(terms != null)
            {
                FingerprintBitMapping mapping = new FingerprintBitMapping();
                TermsEnum termsEnum = terms.iterator();
                int index = 0;

                for(int bit : fp)
                {
                    BytesRef term = new BytesRef(mapping.bitAsString(bit));

                    frequencies[index++] = termsEnum.seekExact(term) ? termsEnum.docFreq() : 0;
                }
            }

            sampleKey = key;
            sampleFrequencies = frequencies;

            return frequencies;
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

            /* the terms of the fingerprint bits, from the rarest one, and the atoms of the query each of them covers */
            private final BytesRef[] terms;
            private final int[][] atoms;


            public SingleSubstructureWeight(IndexSearcher searcher, ScoreMode scoreMode, float boost) throws IOException
            {
                super(SubstructureQuery.this);

                if(fp.isEmpty())
                {
                    this.allWeight = new FieldExistsQuery(field).createWeight(searcher, ScoreMode.COMPLETE_NO_SCORES,
                            boost);
                    this.terms = null;
                    this.atoms = null;
                    return;
                }

                this.allWeight = null;

                int size = fp.size();
                BytesRef[] bitTerms = new BytesRef[size];
                int[][] bitAtoms = new int[size][];
                Integer[] order = new Integer[size];

                /* the bits are ordered by their frequencies in the sample segment, which decides only how well the
                   selected bits screen, not what is found */
                LeafReaderContext sample = getSample(searcher);
                int[] frequencies = sample != null ? getSampleFrequencies(sample) : new int[size];

                FingerprintBitMapping mapping = new FingerprintBitMapping();
                int index = 0;

                for(int bit : fp)
                {
                    Set<Integer> covered = info.get(bit);
                    int position = 0;

                    bitTerms[index] = new BytesRef(mapping.bitAsString(bit));
                    bitAtoms[index] = new int[covered.size()];

                    for(int atom : covered)
                        bitAtoms[index][position++] = atom;

                    order[index] = index;
                    index++;
                }

                Arrays.sort(order, Comparator.comparingInt(i -> frequencies[i]));

                this.terms = new BytesRef[size];
                this.atoms = new int[size][];

                for(int i = 0; i < size; i++)
                {
                    this.terms[i] = bitTerms[order[i]];
                    this.atoms[i] = bitAtoms[order[i]];
                }
            }


            @Override
            public ScorerSupplier scorerSupplier(LeafReaderContext context) throws IOException
            {
                DocIdSetIterator candidates;

                if(allWeight != null)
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
             * Gives the molecules of a segment that have the selected bits of the fingerprint: the rarest bits that
             * together cover every atom of the query enough times. A molecule matching the query has all bits of the
             * fingerprint, so a segment in which a selected bit is missing has no such molecule. Only the selected
             * bits are looked up in the segment.
             */
            private DocIdSetIterator selectCandidates(LeafReaderContext context) throws IOException
            {
                final int maxSize = 32;
                final int atomCoverage = 2;

                Terms segmentTerms = context.reader().terms(field);

                if(segmentTerms == null)
                    return null;

                TermsEnum termsEnum = segmentTerms.iterator();
                List<DocIdSetIterator> selected = new ArrayList<DocIdSetIterator>(maxSize);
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

                    if(!termsEnum.seekExact(terms[i]))
                        return null;

                    for(int a : atoms[i])
                    {
                        if(coverage[a] < atomCoverage)
                        {
                            coverage[a]++;

                            if(coverage[a] == atomCoverage)
                                uncovered--;
                        }
                    }

                    selected.add(termsEnum.postings(null, PostingsEnum.NONE));
                }

                if(selected.isEmpty())
                    return null;

                return selected.size() == 1 ? selected.get(0) : ConjunctionUtils.intersectIterators(selected);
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

                    this.isomorphism = new NativeIsomorphism(moleculeData, restH, searchMode, chargeMode, isotopeMode,
                            radicalMode, stereoMode);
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
}
