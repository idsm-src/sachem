package cz.iocb.sachem.lucene;

import java.util.Comparator;



/*
 * A found molecule: the key of its document (the identifier of a compound, or the address of a row of a table) with
 * the score of the match. The hits are ordered by their scores from the best one, those of one score by their keys.
 */
class Hit
{
    static final Comparator<Hit> comparator = new Comparator<Hit>()
    {
        @Override
        public int compare(Hit x, Hit y)
        {
            if(x.score == y.score)
                return Long.compare(x.key, y.key);

            return Float.compare(y.score, x.score);
        }
    };


    long key;
    float score;


    Hit(long key, float score)
    {
        this.key = key;
        this.score = score;
    }
}
