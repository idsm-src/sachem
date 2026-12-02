package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.Comparator;
import org.apache.lucene.index.NumericDocValues;



/*
 * A found molecule: the key of its document (the identifier of a compound, or the address of a row of a table) with
 * the score of the match. The hits are ordered by their scores from the best one, those of one score by their keys.
 * A hit in an index of an access method that is searched for identifiers has the address of its row besides.
 */
class Hit
{
    static final Comparator<Hit> comparator = new Comparator<Hit>()
    {
        @Override
        public int compare(Hit x, Hit y)
        {
            if(x.score == y.score)
                return x.key != y.key ? Long.compare(x.key, y.key) : Long.compare(x.tid, y.tid);

            return Float.compare(y.score, x.score);
        }
    };


    long key;
    long tid;
    float score;


    Hit(long key, long tid, float score)
    {
        this.key = key;
        this.tid = tid;
        this.score = score;
    }


    /*
     * Reads the key or the address of a document. A document without the value, like that of a row without an
     * identifier, has the least number for it, and so has every document when the value is not asked for.
     */
    static long read(NumericDocValues values, int doc) throws IOException
    {
        return values != null && values.advanceExact(doc) ? values.longValue() : Long.MIN_VALUE;
    }
}
