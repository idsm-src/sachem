package cz.iocb.sachem.lucene;



public class SearchResult
{
    public final String name;
    public final int length;
    public final long[] ids;
    public final long[] tids;
    public final float[] scores;


    public SearchResult(String name)
    {
        this(name, 0, new long[0], null, new float[0]);
    }


    /*
     * The addresses of the rows (tids) come only from an index of an access method searched for the identifiers.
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
