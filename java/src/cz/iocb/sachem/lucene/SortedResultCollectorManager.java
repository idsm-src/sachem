package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.List;
import org.apache.lucene.index.DocValues;
import org.apache.lucene.index.LeafReaderContext;
import org.apache.lucene.index.NumericDocValues;
import org.apache.lucene.search.Collector;
import org.apache.lucene.search.CollectorManager;
import org.apache.lucene.search.LeafCollector;
import org.apache.lucene.search.Scorable;
import org.apache.lucene.search.ScoreMode;



public class SortedResultCollectorManager implements CollectorManager<Collector, SearchResult>
{
    private final String name;
    private final String keyField;
    private final String tidField;
    private final List<Hit> results;


    SortedResultCollectorManager(String name, String keyField, String tidField)
    {
        this.name = name;
        this.keyField = keyField;
        this.tidField = tidField;
        results = Collections.synchronizedList(new ArrayList<Hit>());
    }


    @Override
    public Collector newCollector() throws IOException
    {
        return new Collector()
        {
            @Override
            public LeafCollector getLeafCollector(LeafReaderContext context) throws IOException
            {
                return new LeafCollector()
                {
                    NumericDocValues idField = DocValues.getNumeric(context.reader(), keyField);
                    NumericDocValues tids = tidField != null ? DocValues.getNumeric(context.reader(), tidField) : null;
                    Scorable scorer = null;

                    @Override
                    public void setScorer(Scorable scorer) throws IOException
                    {
                        this.scorer = scorer;
                    }

                    @Override
                    public void collect(int doc) throws IOException
                    {
                        results.add(new Hit(Hit.read(idField, doc), Hit.read(tids, doc), scorer.score()));
                    }
                };
            }

            @Override
            public ScoreMode scoreMode()
            {
                return ScoreMode.COMPLETE;
            }
        };
    }


    @Override
    public SearchResult reduce(Collection<Collector> collectors) throws IOException
    {
        long ids[] = new long[results.size()];
        long tids[] = tidField != null ? new long[results.size()] : null;
        float scores[] = new float[results.size()];

        Collections.sort(results, Hit.comparator);

        for(int i = 0; i < results.size(); i++)
        {
            Hit node = results.get(i);

            ids[i] = node.key;

            if(tids != null)
                tids[i] = node.tid;

            scores[i] = node.score;
        }

        return new SearchResult(name, results.size(), ids, tids, scores);
    }
}
