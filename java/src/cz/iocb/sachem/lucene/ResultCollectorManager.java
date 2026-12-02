package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.Collection;
import java.util.LinkedList;
import java.util.List;
import org.apache.lucene.index.DocValues;
import org.apache.lucene.index.LeafReaderContext;
import org.apache.lucene.index.NumericDocValues;
import org.apache.lucene.search.Collector;
import org.apache.lucene.search.CollectorManager;
import org.apache.lucene.search.LeafCollector;
import org.apache.lucene.search.Scorable;
import org.apache.lucene.search.ScoreMode;
import cz.iocb.sachem.lucene.ResultCollectorManager.ResultCollector;



public class ResultCollectorManager implements CollectorManager<ResultCollector, SearchResult>
{
    private static final int bufferSize = 100000;

    private final String name;
    private final String keyField;
    private final String tidField;


    private static class ResultBuffer
    {
        long[] ids = new long[bufferSize];
        long[] tids;
        float[] scores = new float[bufferSize];
        int possition = 0;

        ResultBuffer(boolean tids)
        {
            this.tids = tids ? new long[bufferSize] : null;
        }
    }


    ResultCollectorManager(String name, String keyField, String tidField)
    {
        this.name = name;
        this.keyField = keyField;
        this.tidField = tidField;
    }


    static class ResultCollector implements Collector
    {
        public final List<ResultBuffer> results = new LinkedList<ResultBuffer>();
        private final String keyField;
        private final String tidField;
        private ResultBuffer result = null;


        ResultCollector(String keyField, String tidField)
        {
            this.keyField = keyField;
            this.tidField = tidField;
        }


        @Override
        public LeafCollector getLeafCollector(LeafReaderContext context) throws IOException
        {
            return new LeafCollector()
            {
                NumericDocValues idField = DocValues.getNumeric(context.reader(), keyField);
                NumericDocValues tids = tidField != null ? DocValues.getNumeric(context.reader(), tidField) : null;
                Scorable scorer = null;

                @Override
                public void collect(int doc) throws IOException
                {
                    if(result == null)
                    {
                        result = new ResultBuffer(tidField != null);
                        results.add(result);
                    }

                    result.ids[result.possition] = Hit.read(idField, doc);

                    if(tids != null)
                        result.tids[result.possition] = Hit.read(tids, doc);

                    result.scores[result.possition] = scorer.score();
                    result.possition++;

                    if(result.possition == bufferSize)
                        result = null;
                }

                @Override
                public void setScorer(Scorable scorer) throws IOException
                {
                    this.scorer = scorer;
                }
            };
        }

        @Override
        public ScoreMode scoreMode()
        {
            return ScoreMode.COMPLETE;
        }
    }


    @Override
    public ResultCollector newCollector() throws IOException
    {
        return new ResultCollector(keyField, tidField);
    }


    @Override
    public SearchResult reduce(Collection<ResultCollector> collectors) throws IOException
    {
        int length = 0;

        for(ResultCollector collector : collectors)
            for(ResultBuffer result : collector.results)
                length += result.possition;

        long[] ids = new long[length];
        long[] tids = tidField != null ? new long[length] : null;
        float[] scores = new float[length];

        int position = 0;

        for(ResultCollector collector : collectors)
        {
            for(ResultBuffer result : collector.results)
            {
                for(int i = 0; i < result.possition; i++)
                {
                    ids[position] = result.ids[i];

                    if(tids != null)
                        tids[position] = result.tids[i];

                    scores[position] = result.scores[i];
                    position++;
                }
            }
        }

        return new SearchResult(name, length, ids, tids, scores);
    }
}
