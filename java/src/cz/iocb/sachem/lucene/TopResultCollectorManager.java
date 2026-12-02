package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import org.apache.lucene.index.DocValues;
import org.apache.lucene.index.IndexReaderContext;
import org.apache.lucene.index.LeafReaderContext;
import org.apache.lucene.index.NumericDocValues;
import org.apache.lucene.search.Collector;
import org.apache.lucene.search.CollectorManager;
import org.apache.lucene.search.LeafCollector;
import org.apache.lucene.search.Scorable;
import org.apache.lucene.search.ScoreMode;



public class TopResultCollectorManager implements CollectorManager<Collector, SearchResult>
{
    private final String name;
    private final String keyField;
    private int limit;
    private int hits = 0;
    private Hit[] heap;
    private ArrayList<Long> timeouted = new ArrayList<Long>();


    TopResultCollectorManager(String name, String keyField, int limit)
    {
        this.name = name;
        this.keyField = keyField;
        this.limit = limit;
    }


    @Override
    public Collector newCollector() throws IOException
    {
        return new Collector()
        {
            @Override
            public LeafCollector getLeafCollector(LeafReaderContext context) throws IOException
            {
                if(heap == null)
                {
                    synchronized(TopResultCollectorManager.this)
                    {
                        if(heap == null)
                        {
                            IndexReaderContext parent = context;

                            while(parent.parent != null)
                                parent = parent.parent;

                            limit = Math.min(limit, parent.reader().maxDoc());
                            heap = new Hit[limit];
                        }
                    }
                }


                return new LeafCollector()
                {
                    NumericDocValues idField = DocValues.getNumeric(context.reader(), keyField);
                    Scorable scorer = null;

                    @Override
                    public void setScorer(Scorable scorer) throws IOException
                    {
                        this.scorer = scorer;
                    }

                    @Override
                    public void collect(int doc) throws IOException
                    {
                        float score = scorer.score();

                        idField.advanceExact(doc);
                        long id = idField.longValue();

                        synchronized(TopResultCollectorManager.this)
                        {
                            /* a target whose matching exceeded the iteration limit is reported apart, not ranked */
                            if(score == 0.0f)
                            {
                                timeouted.add(id);
                            }
                            else if(hits < limit)
                            {
                                heap[hits] = new Hit(id, score);

                                int j = hits++;

                                while(j != 0)
                                {
                                    int p = (j - 1) / 2;

                                    if(Hit.comparator.compare(heap[j], heap[p]) < 0)
                                        break;

                                    Hit node = heap[j];
                                    heap[j] = heap[p];
                                    heap[p] = node;

                                    j = p;
                                }
                            }
                            else if(score > heap[0].score || score == heap[0].score && id < heap[0].key)
                            {
                                Hit node = heap[0];

                                node.key = id;
                                node.score = score;

                                int i = 0;
                                int j = ((i + 1) << 1) - 1;
                                int k = j + 1;

                                if(k < limit && Hit.comparator.compare(heap[k], heap[j]) > 0)
                                    j = k;

                                while(j < limit && Hit.comparator.compare(heap[j], node) > 0)
                                {
                                    heap[i] = heap[j];

                                    i = j;
                                    j = ((i + 1) << 1) - 1;
                                    k = j + 1;

                                    if(k < limit && Hit.comparator.compare(heap[k], heap[j]) > 0)
                                        j = k;
                                }

                                heap[i] = node;
                            }
                        }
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
        long ids[] = new long[hits + timeouted.size()];
        float scores[] = new float[hits + timeouted.size()];

        /* an index without segments (of no compound) gives no leaf to collect, so the heap was never created */
        if(heap != null)
            Arrays.sort(heap, 0, hits, Hit.comparator);
        Collections.sort(timeouted);

        for(int i = 0; i < hits; i++)
        {
            ids[i] = heap[i].key;
            scores[i] = heap[i].score;
        }

        for(int i = 0; i < timeouted.size(); i++)
        {
            ids[hits + i] = timeouted.get(i);
            scores[hits + i] = 0.0f;
        }

        return new SearchResult(name, hits + timeouted.size(), ids, scores);
    }
}
