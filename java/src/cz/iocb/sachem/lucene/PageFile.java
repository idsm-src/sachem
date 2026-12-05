package cz.iocb.sachem.lucene;

import java.util.Arrays;



/*
 * A file of a Lucene index kept in the pages of a relation: its length and the runs of consecutive pages that hold it,
 * in the order of the file. A file does not change once it is written; it is renamed by a copy of it with the other
 * name, which has the same pages.
 */
final class PageFile
{
    /* the bytes of a file that a page holds */
    static final int pageSize = RelationPages.getPageSize();

    final String name;

    /* the number of the file, which a copy under another name keeps */
    final long id;

    final long length;

    /* the first page of each run and the number of its pages */
    final int[] starts;
    final int[] counts;

    /* the number of the pages of the file before each run */
    final long[] firsts;

    /*
     * A file that a change of the index has written and that it removes again before it ends, which no other backend
     * has seen, gives its pages back at once; but only once nothing reads it, which the inputs opened by the directory
     * count (clones and slices are never closed and end with the input they come from).
     */
    int readers = 0;
    boolean removed = false;


    PageFile(String name, long id, long length, int[] starts, int[] counts)
    {
        this.name = name;
        this.id = id;
        this.length = length;
        this.starts = starts;
        this.counts = counts;
        this.firsts = new long[starts.length];

        long pages = 0;

        for(int i = 0; i < starts.length; i++)
        {
            firsts[i] = pages;
            pages += counts[i];
        }

        if(pages < pageCount(length))
            throw new IllegalArgumentException("file " + name + " has fewer pages than its length takes");
    }


    PageFile renamed(String newName)
    {
        return new PageFile(newName, id, length, starts, counts);
    }


    static long pageCount(long length)
    {
        return (length + pageSize - 1) / pageSize;
    }


    /* the run that holds the page of the file of the given index */
    int runOf(long page)
    {
        int run = Arrays.binarySearch(firsts, page);

        return run >= 0 ? run : -run - 2;
    }


    /* the number of the pages that the runs of the file have */
    long pages()
    {
        return starts.length == 0 ? 0 : firsts[starts.length - 1] + counts[starts.length - 1];
    }


    @Override
    public String toString()
    {
        return name;
    }
}
