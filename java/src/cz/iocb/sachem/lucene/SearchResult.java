package cz.iocb.sachem.lucene;



public class SearchResult
{
    public final String name;
    public final int length;
    public final long[] ids;
    public final long[] tids;
    public final float[] scores;

    /*
     * A search that only probed an index of an access method covers the rows of the addresses below this bound; any
     * other search covers all rows.
     */
    public long covered = Long.MAX_VALUE;


    public SearchResult(String name)
    {
        this(name, 0, new long[0], null, new float[0]);
    }


    /*
     * The addresses of the rows (tids) come only from an index of an access method that is asked for them.
     */
    public SearchResult(String name, int length, long[] ids, long[] tids, float[] scores)
    {
        this.name = name;
        this.length = length;
        this.ids = ids;
        this.tids = tids;
        this.scores = scores;
    }
}
