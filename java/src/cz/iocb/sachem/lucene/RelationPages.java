package cz.iocb.sachem.lucene;

import java.io.IOException;



/*
 * The pages of the relation of an index of the access method, as the backend writes them (see storage.c), and what the
 * Java side needs to read them from the files of the relation by itself. The methods that take a relation may be
 * called only by the thread of the backend (see BackendThread), and only for a relation that the backend has opened
 * for the current transaction: the relation is given by the handle that the backend has given for it, and writing
 * takes a relation that the backend has opened for a change. A failure of the database is reported as an IOException;
 * the backend reports the failure itself once the call from the backend has ended, and refuses to read or write
 * anything until then.
 *
 * A page holds PageFile.pageSize bytes of a file, after the header of the page.
 */
final class RelationPages
{
    /* what readMeta returns for an index that has no list of its files yet */
    static final int noBlock = -1;


    private RelationPages()
    {
    }


    /*
     * The bytes of a file that a page holds (PageFile.pageSize). The class has no state, as the backend registers its
     * methods after it has loaded it, which initializes it.
     */
    static native int getPageSize();


    /*
     * Writes the given consecutive pages of the relation with what they are to hold of a file: pageSize bytes of the
     * source from the offset on for each page, and the bytes left for the last one, at most length bytes in all. A
     * page that the relation does not have yet is added to it, which takes that the pages before it are there.
     */
    static native void write(long relation, int block, int count, byte[] source, int offset, int length)
            throws IOException;


    /* the number of the pages of the relation */
    static native int blocks(long relation) throws IOException;


    /*
     * Reads the meta page: the generation, the first page and the length of the list of the files, and the number of
     * the pages that the files use (see PageDirectory).
     */
    static native long[] readMeta(long relation) throws IOException;


    /* writes the meta page: the files of the relation are those of the list in the given pages from now on */
    static native void writeMeta(long relation, long generation, int directory, long length, int end)
            throws IOException;


    /*
     * The next transaction identifier, by which the pages of a file removed now are marked: they may be used again
     * once no transaction older than it can read them (isRemovable).
     */
    static native long nextTransaction() throws IOException;


    /*
     * Gives the current transaction an identifier unless it has one, so that its end lets the pages marked by the
     * identifiers up to its own be used again.
     */
    static native void assignTransaction() throws IOException;


    /* tells whether no transaction can read the pages marked by the given transaction identifier any more */
    static native boolean isRemovable(long transaction) throws IOException;


    /*
     * Writes into the log that the pages marked by the given transaction identifier are used again, so that a standby
     * cancels the queries that could still read them before it replays their writes.
     */
    static native void logReuse(long relation, long transaction) throws IOException;


    /* tells whether the query is to be cancelled; may be called by any thread */
    static native boolean isQueryCancelled();


    /* tells whether a relation of the database still has the files of the given handle */
    static native boolean isLive(long relation) throws IOException;


    /*
     * The path of the first file of the relation, from which the pages are read. The other files of a larger relation
     * have the number of the file after a dot.
     */
    static native String getPath(long relation) throws IOException;


    /* the number of the pages of a file of a relation */
    static native int getSegmentPages();


    /* the size of a page with its header */
    static native int getBlockSize();
}
