package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeoutException;
import org.apache.lucene.document.IntPoint;
import org.apache.lucene.index.BinaryDocValues;
import org.apache.lucene.index.DocValues;
import org.apache.lucene.index.LeafReaderContext;
import org.apache.lucene.index.Term;
import org.apache.lucene.search.BooleanClause;
import org.apache.lucene.search.BooleanQuery;
import org.apache.lucene.search.BooleanQuery.Builder;
import org.apache.lucene.search.ConstantScoreQuery;
import org.apache.lucene.search.DisjunctionMaxQuery;
import org.apache.lucene.search.DocIdSetIterator;
import org.apache.lucene.search.Explanation;
import org.apache.lucene.search.IndexSearcher;
import org.apache.lucene.search.Query;
import org.apache.lucene.search.QueryVisitor;
import org.apache.lucene.search.ScoreMode;
import org.apache.lucene.search.Scorer;
import org.apache.lucene.search.ScorerSupplier;
import org.apache.lucene.search.TermQuery;
import org.apache.lucene.search.TwoPhaseIterator;
import org.apache.lucene.search.Weight;
import org.apache.lucene.util.BytesRef;
import org.openscience.cdk.exception.CDKException;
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
import cz.iocb.sachem.molecule.NativeIsomorphism.QueryCancelException;
import cz.iocb.sachem.molecule.RadicalMode;
import cz.iocb.sachem.molecule.StereoMode;
import cz.iocb.sachem.molecule.TautomerMode;



public class SimilarStructureQuery extends Query
{
    public final static int iterationSizeOffset = 1 << 28;

    private final String field;
    private final String query;
    private final AromaticityMode aromaticityMode;
    private final TautomerMode tautomerMode;
    private final float threshold;
    private final int similarityRadius;
    private final Query subquery;
    private final List<SingleSimilarityQuery> singles = new ArrayList<SingleSimilarityQuery>();
    final String name;

    /* the number of the molecules of an index that an estimate compares with the query */
    private static final int sampleSize = 2000;


    public SimilarStructureQuery(String field, String query, float threshold, int similarityRadius,
            AromaticityMode aromaticityMode, TautomerMode tautomerMode)
            throws CDKException, IOException, TimeoutException
    {
        this.field = field;
        this.query = query;
        this.threshold = threshold;
        this.similarityRadius = similarityRadius;
        this.aromaticityMode = aromaticityMode;
        this.tautomerMode = tautomerMode;

        QueryMolecule queryMolecule = MoleculeCreator.translateQuery(query, ChargeMode.DEFAULT_AS_UNCHARGED,
                IsotopeMode.DEFAULT_AS_STANDARD, RadicalMode.DEFAULT_AS_STANDARD, StereoMode.IGNORE, aromaticityMode,
                tautomerMode);

        this.name = queryMolecule.name;

        ArrayList<Query> subqueries = new ArrayList<Query>(queryMolecule.tautomers.size());

        /*
         * The tautomers that differ only in what the fingerprint does not tell, like in their hydrogens or charges,
         * have the same fingerprint, which is searched once.
         */
        Set<List<List<Integer>>> fingerprints = new HashSet<List<List<Integer>>>();

        for(IAtomContainer molecule : queryMolecule.tautomers)
        {
            SingleSimilarityQuery single = new SingleSimilarityQuery(molecule);

            if(fingerprints.add(single.fp))
            {
                subqueries.add(single);
                singles.add(single);
            }
        }

        this.subquery = new DisjunctionMaxQuery(subqueries, 0);
    }


    /*
     * Estimates the fraction of the molecules of an index that the query finds, by a sample of them: molecules of
     * the largest segment taken at even distances are compared with the query as a search compares them. A query that
     * finds none of them is taken to find half a molecule of so many, so the least estimate is as fine as the sample
     * is large.
     */
    public double estimate(IndexSearcher searcher) throws IOException
    {
        LeafReaderContext sample = null;

        for(LeafReaderContext context : searcher.getIndexReader().leaves())
            if(sample == null || context.reader().maxDoc() > sample.reader().maxDoc())
                sample = context;

        if(sample == null)
            return 0;

        BinaryDocValues values = DocValues.getBinary(sample.reader(), field);
        int limit = sample.reader().maxDoc();
        int step = Math.max(limit / sampleSize, 1);
        int compared = 0;
        int found = 0;

        for(int doc = step / 2; doc < limit; doc += step)
        {
            /* a document of a molecule that could not be indexed has no fingerprint */
            if(!values.advanceExact(doc))
                continue;

            BytesRef data = values.binaryValue();

            compared++;

            for(SingleSimilarityQuery single : singles)
            {
                if(single.getSimilarity(data) >= threshold)
                {
                    found++;
                    break;
                }
            }
        }

        if(compared == 0)
            return 0;

        return Math.max(found, 0.5) / compared;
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


    private boolean equalsTo(SimilarStructureQuery other)
    {
        return field.equals(other.field) && query.equals(other.query) && aromaticityMode.equals(other.aromaticityMode)
                && tautomerMode.equals(other.tautomerMode) && threshold == other.threshold
                && similarityRadius == other.similarityRadius;
    }


    @Override
    public int hashCode()
    {
        int result = classHash();
        result = 31 * result + field.hashCode();
        result = 31 * result + query.hashCode();
        result = 3 * result + aromaticityMode.hashCode();
        result = 3 * result + tautomerMode.hashCode();
        return result;
    }


    @Override
    public String toString(String field)
    {
        //TODO:
        return "SimilaritySearchQuery(...)";
    }


    class SingleSimilarityQuery extends Query
    {
        private final Query parentQuery;
        private final IAtomContainer tautomer;

        private final List<List<Integer>> fp;
        private final int fpSize;


        SingleSimilarityQuery(IAtomContainer tautomer) throws CDKException, IOException
        {
            this.parentQuery = SimilarStructureQuery.this;
            this.tautomer = tautomer;

            BinaryMolecule molecule = new BinaryMolecule(BinaryMoleculeBuilder.asBytes(tautomer, false));

            this.fp = IOCBFingerprint.getSimilarityFingerprint(molecule, similarityRadius);
            this.fpSize = fp.stream().map(i -> i.size()).reduce(0, Integer::sum);
        }


        /*
         * The similarity of the query and a molecule of an index, given by the fingerprint that the index keeps for
         * it: the bits of the fingerprints of the two that they share, of the bits that either has, by the radii
         * of the fingerprint of the query.
         */
        float getSimilarity(BytesRef data)
        {
            int offset = data.offset;
            int dbSize = 0;
            int shared = 0;

            for(List<Integer> iteration : fp)
            {
                int size = 0;

                for(int b = 0; b < Integer.BYTES; b++)
                    size |= Byte.toUnsignedInt(data.bytes[offset + b]) << (b * 8);

                for(int idx = 0, i = 1; i <= size; i++)
                {
                    int value = 0;

                    for(int b = 0; b < 4; b++)
                        value |= Byte.toUnsignedInt(data.bytes[offset + i * Integer.BYTES + b]) << (b * 8);

                    while(idx < iteration.size() && iteration.get(idx) < value)
                        idx++;

                    if(idx == iteration.size())
                        break;

                    if(iteration.get(idx) == value)
                    {
                        shared++;
                        idx++;
                    }
                }

                offset += (size + 1) * Integer.BYTES;
                dbSize += size;
            }

            return shared / (float) (fpSize + dbSize - shared);
        }


        @Override
        public Weight createWeight(IndexSearcher searcher, ScoreMode scoreMode, float boost) throws IOException
        {
            return new SingleSimilarityWeight(searcher, scoreMode, boost);
        }


        @Override
        public boolean equals(Object other)
        {
            return sameClassAs(other) && equalsTo(getClass().cast(other));
        }


        private boolean equalsTo(SingleSimilarityQuery other)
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
            return "SimilaritySearchQuery.SingleSimilarityQuery(...)";
        }


        class SingleSimilarityWeight extends Weight
        {
            private final Weight innerWeight;


            public SingleSimilarityWeight(IndexSearcher searcher, ScoreMode scoreMode, float boost) throws IOException
            {
                super(SimilarStructureQuery.this);

                Builder builder = new BooleanQuery.Builder();
                FingerprintBitMapping mapping = new FingerprintBitMapping();

                /*
                 * The sizes of the fingerprints that can reach the threshold, among the values of the radius; computed
                 * in double and long, as the upper bound overflowed an int for a low threshold and nothing was found.
                 */
                long low = (long) Math.floor(fpSize * (double) threshold);
                long high = (long) Math.min(Math.ceil(fpSize / (double) threshold), iterationSizeOffset - 1);
                int min = (int) (similarityRadius * (long) iterationSizeOffset + low);
                int max = (int) (similarityRadius * (long) iterationSizeOffset + high);

                builder.add(IntPoint.newRangeQuery(field, min, max), BooleanClause.Occur.MUST);

                for(int bit : selectFingerprintBits(searcher))
                    builder.add(new TermQuery(new Term(field, mapping.bitAsString(bit))), BooleanClause.Occur.SHOULD);

                builder.setMinimumNumberShouldMatch(1);

                this.innerWeight = new ConstantScoreQuery(builder.build()).createWeight(searcher, scoreMode, boost);
            }


            @Override
            public ScorerSupplier scorerSupplier(LeafReaderContext context) throws IOException
            {
                Scorer scorer = innerWeight.scorer(context);

                if(scorer == null)
                    return null;

                return new DefaultScorerSupplier(new SingleSimilarityScorer(context, scorer));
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


            private Set<Integer> selectFingerprintBits(IndexSearcher searcher) throws IOException
            {
                int limit = (int) Math.ceil(fpSize * (1 - threshold));

                FingerprintBitMapping mapping = new FingerprintBitMapping();
                Map<Integer, Integer> bits = new HashMap<Integer, Integer>();
                List<int[]> ordered = new ArrayList<int[]>();

                for(List<Integer> segment : fp)
                {
                    for(Integer i : segment)
                    {
                        Integer count = bits.get(i);

                        if(count == null)
                        {
                            bits.put(i, 1);
                            ordered.add(new int[] {
                                    searcher.getIndexReader().docFreq(new Term(field, mapping.bitAsString(i))), i });
                        }
                        else
                        {
                            bits.put(i, count + 1);
                        }
                    }
                }

                /* the rarest bits first; all bits are kept, as the screen is complete only once their count exceeds the limit */
                ordered.sort(Comparator.comparingInt(e -> e[0]));


                Set<Integer> selected = new HashSet<Integer>();

                int count = 0;

                for(int[] entry : ordered)
                {
                    selected.add(entry[1]);
                    count += bits.get(entry[1]);

                    if(count > limit)
                        break;
                }

                return selected;
            }


            class SingleSimilarityScorer extends Scorer
            {
                private int docID = -1;
                private float score = 0;
                private final Scorer innerScorer;
                private final BinaryDocValues molDocValue;
                private TwoPhaseIterator twoPhaseIterator = null;


                protected SingleSimilarityScorer(LeafReaderContext context, Scorer scorer) throws IOException
                {
                    this.innerScorer = scorer;
                    this.molDocValue = DocValues.getBinary(context.reader(), field);
                }


                @Override
                public int docID()
                {
                    return innerScorer.iterator().docID();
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
                    if(NativeIsomorphism.isQueryCancelled())
                        throw new QueryCancelException();

                    molDocValue.advanceExact(docID);

                    float similarity = getSimilarity(molDocValue.binaryValue());

                    if(similarity < threshold)
                        return false;

                    score = similarity;
                    return true;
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
                        DocIdSetIterator approximation = innerScorer.iterator();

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
