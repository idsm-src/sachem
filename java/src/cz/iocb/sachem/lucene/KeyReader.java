package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.List;
import org.apache.lucene.index.DirectoryReader;
import org.apache.lucene.index.DocValues;
import org.apache.lucene.index.LeafReaderContext;
import org.apache.lucene.index.NumericDocValues;
import org.apache.lucene.store.Directory;
import org.apache.lucene.store.FSDirectory;
import org.apache.lucene.util.Bits;



/*
 * Reads the keys of all documents of an index of an access method, which are the addresses of the rows that have a
 * document, piece by piece. The index is read as it is when the reader is opened: the documents added or removed
 * meanwhile are not taken into account.
 */
public class KeyReader
{
    private final Directory folder;
    private final DirectoryReader reader;
    private final List<LeafReaderContext> leaves;

    private int leaf = 0;
    private int doc = 0;
    private NumericDocValues values = null;
    private Bits live = null;


    public KeyReader(String path) throws IOException
    {
        this(FSDirectory.open(Paths.get(path)));
    }


    /* reads the keys of an index of an access method whose files are in the pages of the relation of the handle */
    public KeyReader(long relation) throws IOException
    {
        this(PageDirectory.open(relation));
    }


    private KeyReader(Directory directory) throws IOException
    {
        folder = directory;

        try
        {
            reader = DirectoryReader.open(folder);
        }
        catch(Throwable e)
        {
            folder.close();
            throw e;
        }

        leaves = reader.leaves();
    }


    /*
     * Returns the keys of the next documents, at most as many as the limit says, and none at the end of the index.
     */
    public long[] next(int limit) throws IOException
    {
        long[] keys = new long[limit];
        int count = 0;

        while(count < limit && leaf < leaves.size())
        {
            LeafReaderContext context = leaves.get(leaf);

            if(values == null)
            {
                values = DocValues.getNumeric(context.reader(), Settings.tidFieldName);
                live = context.reader().getLiveDocs();
            }

            int maxDoc = context.reader().maxDoc();

            while(count < limit && doc < maxDoc)
            {
                if((live == null || live.get(doc)) && values.advanceExact(doc))
                    keys[count++] = values.longValue();

                doc++;
            }

            if(doc == maxDoc)
            {
                leaf++;
                doc = 0;
                values = null;
            }
        }

        return count == limit ? keys : Arrays.copyOf(keys, count);
    }


    public void close() throws IOException
    {
        try
        {
            reader.close();
        }
        finally
        {
            folder.close();
        }
    }
}
