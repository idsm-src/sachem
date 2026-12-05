package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.Arrays;
import org.apache.lucene.document.Document;
import org.apache.lucene.index.BaseTermsEnum;
import org.apache.lucene.index.CodecReader;
import org.apache.lucene.index.DirectoryReader;
import org.apache.lucene.index.FilterLeafReader;
import org.apache.lucene.index.ImpactsEnum;
import org.apache.lucene.index.IndexWriter;
import org.apache.lucene.index.IndexWriterConfig;
import org.apache.lucene.index.IndexableField;
import org.apache.lucene.index.LeafReader;
import org.apache.lucene.index.NoMergePolicy;
import org.apache.lucene.index.PostingsEnum;
import org.apache.lucene.index.SlowCodecReaderWrapper;
import org.apache.lucene.index.SlowImpactsEnum;
import org.apache.lucene.index.Terms;
import org.apache.lucene.index.TermsEnum;
import org.apache.lucene.search.similarities.BooleanSimilarity;
import org.apache.lucene.store.ByteBuffersDirectory;
import org.apache.lucene.util.BytesRef;



/*
 * A run of the documents of an index that is built: the documents that one thread has made and that become a segment
 * of the index together.
 *
 * A molecule has about a thousand bits of its fingerprints, most of which few molecules have, and a writer of an
 * index, which looks every term of a document up among the terms of its segment and keeps a list of documents for
 * each, takes more time for them than making the fingerprints does. So the bits do not go through a writer here. A
 * run keeps them as numbers, a bit with its document, and sorts them when it ends, which gives the terms of the
 * fingerprint fields in their order, each with its documents in theirs. The rest of the documents (their keys, the
 * molecules and what else a search reads, the kinds of the atoms) is written by a writer of its own into the memory,
 * as a segment in which the fingerprint fields have no terms. The segment is then read with the sorted bits as the
 * terms of those fields, and added to the index so: the index writes its segment of the run from what it is given,
 * as it does when it merges segments.
 *
 * A document is known in a run by its number, which is the order in which the run got it; the segment in the memory
 * numbers the documents alike, as one thread writes it at once.
 */
final class FingerprintRun
{
    /* the fields of the fingerprints whose bits a run keeps, in the order of the fingerprints given with a document */
    static final String[] fields = { Settings.substructureFieldName, Settings.similarityFieldName };

    /* a posting is the key of its term with the number of its document in so many low bits */
    private static final int documentBits = 24;
    private static final int documentLimit = (1 << documentBits) - 1;

    /* what a posting takes in the memory, and what a run may take at most whatever it is allowed */
    private static final long postingBytes = Long.BYTES;
    private static final long byteLimit = 512L * 1024 * 1024;

    private final IndexWriter index;
    private final long maxBytes;
    private final int maxDocuments;

    private ByteBuffersDirectory directory;
    private IndexWriter writer;
    private DirectoryReader reader;
    private final long[][] postings = new long[fields.length][];
    private final int[] counts = new int[fields.length];
    private int documents;
    private long bytes;


    /*
     * A run of an index that takes so much memory and so many documents at most (zero for no limit of the
     * documents).
     */
    FingerprintRun(IndexWriter index, long maxBytes, int maxDocuments)
    {
        this.index = index;
        this.maxBytes = Math.min(maxBytes, byteLimit);
        this.maxDocuments = maxDocuments > 0 ? Math.min(maxDocuments, documentLimit) : documentLimit;
    }


    /*
     * Adds a document, whose fingerprint fields have no terms, with the bits of its fingerprints, which are null for
     * a document that has none. The run is written into the index when it has grown to what it may take.
     */
    void add(Document document, int[][] fingerprints) throws IOException
    {
        if(writer == null)
        {
            IndexWriterConfig config = new IndexWriterConfig(null);

            /* the documents are written as one segment when the run ends */
            config.setRAMBufferSizeMB(IndexWriterConfig.DEFAULT_RAM_PER_THREAD_HARD_LIMIT_MB);
            config.setMergePolicy(NoMergePolicy.INSTANCE);
            config.setSimilarity(new BooleanSimilarity());

            directory = new ByteBuffersDirectory();
            writer = new IndexWriter(directory, config);
        }

        writer.addDocument(document);

        /* the molecule and what else a search reads of a document */
        for(IndexableField field : document.getFields())
            if(field.binaryValue() != null)
                bytes += field.binaryValue().length;

        for(int field = 0; field < fields.length; field++)
        {
            int[] bits = fingerprints[field];

            if(bits == null)
                continue;

            int count = counts[field];
            int length = postings[field] != null ? postings[field].length : 0;

            /* the memory of the postings is counted as it is taken */
            if(count + bits.length > length)
            {
                int grown = Math.max(count + bits.length + (count + bits.length) / 2, 1 << 16);

                postings[field] = Arrays.copyOf(length > 0 ? postings[field] : new long[0], grown);
                bytes += postingBytes * (grown - length);
            }

            for(int bit : bits)
                postings[field][count++] = FingerprintBitMapping.getKey(bit) << documentBits | documents;

            counts[field] = count;
        }

        documents++;

        if(bytes >= maxBytes || documents >= maxDocuments)
            flush();
    }


    /* whether the run has no document */
    boolean isEmpty()
    {
        return writer == null;
    }


    /* writes the documents of the run into the index as a segment of it, after which the run is empty */
    void flush() throws IOException
    {
        if(writer == null)
            return;

        try
        {
            index.addIndexes(read());
        }
        finally
        {
            discard();
        }
    }


    /*
     * Ends the run: gives its documents as a segment, with the sorted bits as the terms of the fingerprint fields,
     * which the index can add, alone or together with other runs. The segment is read until the run is discarded.
     */
    CodecReader read() throws IOException
    {
        writer.close();
        reader = DirectoryReader.open(directory);

        if(reader.leaves().size() != 1 || reader.maxDoc() != documents || reader.numDocs() != documents)
            throw new IOException("the documents of a run are not one segment");

        Terms[] terms = new Terms[fields.length];

        for(int field = 0; field < fields.length; field++)
        {
            if(counts[field] == 0)
                continue;

            Arrays.sort(postings[field], 0, counts[field]);
            terms[field] = new RunTerms(postings[field], counts[field], documents);
        }

        return SlowCodecReaderWrapper.wrap(new RunReader(reader.leaves().get(0).reader(), terms));
    }


    /* gives the run up with what it has */
    void discard() throws IOException
    {
        try
        {
            if(reader != null)
                reader.close();

            if(writer != null && writer.isOpen())
                writer.rollback();

            if(directory != null)
                directory.close();
        }
        finally
        {
            reader = null;
            writer = null;
            directory = null;
            documents = 0;
            bytes = 0;

            for(int field = 0; field < fields.length; field++)
            {
                postings[field] = null;
                counts[field] = 0;
            }
        }
    }


    /* the segment of the run in the memory, with the bits of the run as the terms of the fingerprint fields */
    private static final class RunReader extends FilterLeafReader
    {
        private final Terms[] terms;


        private RunReader(LeafReader segment, Terms[] terms)
        {
            super(segment);
            this.terms = terms;
        }


        @Override
        public Terms terms(String field) throws IOException
        {
            for(int i = 0; i < fields.length; i++)
                if(fields[i].equals(field))
                    return terms[i];

            return super.terms(field);
        }


        @Override
        public CacheHelper getCoreCacheHelper()
        {
            return null;
        }


        @Override
        public CacheHelper getReaderCacheHelper()
        {
            return null;
        }
    }


    /* the terms of a fingerprint field of a run: the sorted postings, those of a term next to each other */
    private static final class RunTerms extends Terms
    {
        private final long[] postings;
        private final int count;
        private final long size;
        private final int documentCount;


        private RunTerms(long[] postings, int count, int documents)
        {
            this.postings = postings;
            this.count = count;

            boolean[] seen = new boolean[documents];
            long size = 0;
            int documentCount = 0;

            for(int i = 0; i < count; i++)
            {
                int document = (int) (postings[i] & documentLimit);

                if(i == 0 || postings[i] >>> documentBits != postings[i - 1] >>> documentBits)
                    size++;

                if(!seen[document])
                {
                    seen[document] = true;
                    documentCount++;
                }
            }

            this.size = size;
            this.documentCount = documentCount;
        }


        @Override
        public TermsEnum iterator()
        {
            return new RunTermsEnum(postings, count);
        }


        @Override
        public long size()
        {
            return size;
        }


        @Override
        public long getSumTotalTermFreq()
        {
            return count;
        }


        @Override
        public long getSumDocFreq()
        {
            return count;
        }


        @Override
        public int getDocCount()
        {
            return documentCount;
        }


        @Override
        public boolean hasFreqs()
        {
            return false;
        }


        @Override
        public boolean hasOffsets()
        {
            return false;
        }


        @Override
        public boolean hasPositions()
        {
            return false;
        }


        @Override
        public boolean hasPayloads()
        {
            return false;
        }


        @Override
        public BytesRef getMin()
        {
            return getTerm(postings[0] >>> documentBits);
        }


        @Override
        public BytesRef getMax()
        {
            return getTerm(postings[count - 1] >>> documentBits);
        }


        private static BytesRef getTerm(long key)
        {
            BytesRef term = new BytesRef(new byte[FingerprintBitMapping.length]);

            FingerprintBitMapping.writeKey(key, term.bytes);
            term.length = FingerprintBitMapping.length;

            return term;
        }
    }


    private static final class RunTermsEnum extends BaseTermsEnum
    {
        private final long[] postings;
        private final int count;
        private final BytesRef term = new BytesRef(new byte[FingerprintBitMapping.length]);

        /* the postings of the term that the enumeration is at: from begin to end; before the first term, none */
        private int begin = 0;
        private int end = 0;


        private RunTermsEnum(long[] postings, int count)
        {
            this.postings = postings;
            this.count = count;
            this.term.length = FingerprintBitMapping.length;
        }


        /* moves to the term whose postings begin at the given place; returns it, or null at the end */
        private BytesRef moveTo(int place)
        {
            begin = place;
            end = place;

            if(place >= count)
                return null;

            long key = postings[place] >>> documentBits;

            while(end < count && postings[end] >>> documentBits == key)
                end++;

            FingerprintBitMapping.writeKey(key, term.bytes);

            return term;
        }


        @Override
        public BytesRef next()
        {
            return moveTo(end);
        }


        @Override
        public SeekStatus seekCeil(BytesRef text)
        {
            /* the first posting of the first term that is not before the text */
            int low = 0;
            int high = count;
            byte[] bytes = new byte[FingerprintBitMapping.length];
            BytesRef other = new BytesRef(bytes);

            while(low < high)
            {
                int middle = (low + high) >>> 1;

                FingerprintBitMapping.writeKey(postings[middle] >>> documentBits, bytes);

                if(other.compareTo(text) < 0)
                    low = middle + 1;
                else
                    high = middle;
            }

            if(moveTo(low) == null)
                return SeekStatus.END;

            return term.equals(text) ? SeekStatus.FOUND : SeekStatus.NOT_FOUND;
        }


        @Override
        public void seekExact(long ord)
        {
            throw new UnsupportedOperationException();
        }


        @Override
        public BytesRef term()
        {
            return term;
        }


        @Override
        public long ord()
        {
            throw new UnsupportedOperationException();
        }


        @Override
        public int docFreq()
        {
            return end - begin;
        }


        @Override
        public long totalTermFreq()
        {
            return end - begin;
        }


        @Override
        public PostingsEnum postings(PostingsEnum reuse, int flags)
        {
            return new RunPostings(postings, begin, end);
        }


        @Override
        public ImpactsEnum impacts(int flags)
        {
            return new SlowImpactsEnum(postings(null, flags));
        }
    }


    /* the documents of a term */
    private static final class RunPostings extends PostingsEnum
    {
        private final long[] postings;
        private final int end;
        private final int cost;
        private int place;
        private int document = -1;


        private RunPostings(long[] postings, int begin, int end)
        {
            this.postings = postings;
            this.place = begin;
            this.end = end;
            this.cost = end - begin;
        }


        @Override
        public int docID()
        {
            return document;
        }


        @Override
        public int nextDoc()
        {
            return document = place < end ? (int) (postings[place++] & documentLimit) : NO_MORE_DOCS;
        }


        @Override
        public int advance(int target) throws IOException
        {
            return slowAdvance(target);
        }


        @Override
        public long cost()
        {
            return cost;
        }


        @Override
        public int freq()
        {
            return 1;
        }


        @Override
        public int nextPosition()
        {
            return -1;
        }


        @Override
        public int startOffset()
        {
            return -1;
        }


        @Override
        public int endOffset()
        {
            return -1;
        }


        @Override
        public BytesRef getPayload()
        {
            return null;
        }
    }
}
