package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.nio.file.Paths;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.ArrayBlockingQueue;
import java.util.concurrent.ConcurrentLinkedQueue;
import org.apache.lucene.document.BinaryDocValuesField;
import org.apache.lucene.document.Document;
import org.apache.lucene.document.Field;
import org.apache.lucene.document.FieldType;
import org.apache.lucene.document.IntPoint;
import org.apache.lucene.document.LongPoint;
import org.apache.lucene.document.NumericDocValuesField;
import org.apache.lucene.document.StoredField;
import org.apache.lucene.document.StringField;
import org.apache.lucene.index.DirectoryReader;
import org.apache.lucene.index.FieldInfo;
import org.apache.lucene.index.FieldInfos;
import org.apache.lucene.index.IndexOptions;
import org.apache.lucene.index.IndexWriter;
import org.apache.lucene.index.IndexWriterConfig;
import org.apache.lucene.index.MergePolicy;
import org.apache.lucene.index.SegmentCommitInfo;
import org.apache.lucene.index.SegmentInfos;
import org.apache.lucene.index.SerialMergeScheduler;
import org.apache.lucene.index.TieredMergePolicy;
import org.apache.lucene.search.similarities.BooleanSimilarity;
import org.apache.lucene.store.FSDirectory;
import org.apache.lucene.util.BytesRef;
import org.openscience.cdk.interfaces.IAtomContainer;
import cz.iocb.sachem.fingerprint.IOCBFingerprint;
import cz.iocb.sachem.molecule.BinaryMolecule;
import cz.iocb.sachem.molecule.BinaryMoleculeBuilder;
import cz.iocb.sachem.molecule.InChITools.InChIException;
import cz.iocb.sachem.molecule.MoleculeCreator;



public class Indexer
{
    private static class IndexItem
    {
        private long key;
        private long id;
        private byte[] molecule;
        private String message;

        private IndexItem(long key, long id, byte[] molecule, String message)
        {
            this.key = key;
            this.id = id;
            this.molecule = molecule;
            this.message = message;
        }
    }


    public static class IndexError
    {
        public final long id;
        public final String message;

        private IndexError(long id, String message)
        {
            this.id = id;
            this.message = message;
        }
    }


    /*
     * The bits of a fingerprint are searched only for the molecules that have them, so their fields index neither the
     * frequencies and the positions of the bits nor the norms, which a text field does.
     */
    private static final FieldType fingerprintType = new FieldType();

    static
    {
        fingerprintType.setIndexOptions(IndexOptions.DOCS);
        fingerprintType.setTokenized(true);
        fingerprintType.setOmitNorms(true);
        fingerprintType.freeze();
    }


    /* megabytes: segments up to this size are merged with each other also in an index of small segments */
    private static final double minimumMergedSegmentSize = 64;

    private FSDirectory folder;
    private IndexWriter indexer;
    private int segments;

    /*
     * The documents of an index of an access method are keyed by the addresses of the rows of its table (tids). Such
     * an index keeps as well what is to be said about the molecule of a row: with the document of a molecule that is
     * indexed with a warning, and in a document of its own for a molecule that cannot be indexed, which no search
     * finds. The documents of the other indexes are keyed by the identifiers of the compounds.
     */
    private boolean tids;

    /* the types of the fields of the fingerprints, which are those of the index when it has the fields already */
    private FieldType substructureType;
    private FieldType similarityType;

    private Thread[] documentThreads;
    private Thread indexThread;
    private ArrayBlockingQueue<IndexItem> moleculeQueue;
    private ArrayBlockingQueue<Document> documentQueue;


    private volatile Throwable exception;

    /* the molecules whose documents cannot be created, which are reported instead of ending the synchronization */
    private final ConcurrentLinkedQueue<IndexError> errors = new ConcurrentLinkedQueue<IndexError>();


    public void begin(String path, int maxSegments, int bufferedDocs, double bufferSize, boolean tids)
            throws IOException
    {
        open(path, maxSegments, bufferedDocs, bufferSize, tids, false);
    }


    /*
     * Opens an index of an access method for a batch of changes of its rows, which commitChanges ends. Such batches
     * come one after another for as long as the index exists, so the index is not merged into its segments at the end
     * of each, as commit does: the policy below keeps the number of the segments bounded instead.
     */
    public void beginChanges(String path, int maxSegments, int bufferedDocs, double bufferSize) throws IOException
    {
        open(path, maxSegments, bufferedDocs, bufferSize, true, true);
    }


    private void open(String path, int maxSegments, int bufferedDocs, double bufferSize, boolean tids, boolean changes)
            throws IOException
    {
        this.tids = tids;
        folder = FSDirectory.open(Paths.get(path));

        if(bufferedDocs <= 0)
            bufferedDocs = IndexWriterConfig.DISABLE_AUTO_FLUSH;

        if(bufferSize <= 0)
            bufferSize = IndexWriterConfig.DISABLE_AUTO_FLUSH;

        try
        {
            selectFingerprintTypes();

            MergePolicy policy = changes ? createChangePolicy(maxSegments) : new BalancedMergePolicy();

            IndexWriterConfig config = new IndexWriterConfig(null);

            config.setMaxBufferedDocs(bufferedDocs);
            config.setRAMBufferSizeMB(bufferSize);

            config.setMergePolicy(policy);
            config.setSimilarity(new BooleanSimilarity());
            config.setMergeScheduler(new SerialMergeScheduler());

            final int cores = Runtime.getRuntime().availableProcessors();
            indexer = new IndexWriter(folder, config);
            segments = maxSegments;

            moleculeQueue = new ArrayBlockingQueue<IndexItem>(128 * cores);
            documentQueue = new ArrayBlockingQueue<Document>(bufferedDocs > 0 ? 2 * bufferedDocs : 128 * cores);

            documentThreads = new Thread[cores];

            for(int i = 0; i < cores; i++)
            {
                Thread thread = new Thread()
                {
                    @Override
                    public void run()
                    {
                        while(true)
                        {
                            try
                            {
                                IndexItem item = moleculeQueue.take();

                                if(item.molecule == null)
                                    return;

                                if(exception != null)
                                    continue;

                                Document document;

                                try
                                {
                                    document = createDocument(item);
                                }
                                catch(Exception e)
                                {
                                    errors.add(new IndexError(item.key, e.toString()));

                                    if(Indexer.this.tids)
                                        documentQueue.put(createErrorDocument(item.key, item.id, e.toString()));

                                    continue;
                                }

                                documentQueue.put(document);
                            }
                            catch(Throwable e)
                            {
                                recordException(e);
                            }
                        }
                    }
                };

                thread.setDaemon(true);
                thread.start();

                documentThreads[i] = thread;
            }


            Thread thread = new Thread()
            {
                @Override
                public void run()
                {
                    /* after a failure, the documents are still taken so that the document threads do not block */
                    while(true)
                    {
                        try
                        {
                            Document document = documentQueue.take();

                            if(document.getFields().isEmpty())
                                return;

                            if(exception != null)
                                continue;

                            indexer.addDocument(document);
                        }
                        catch(Throwable e)
                        {
                            recordException(e);
                        }
                    }
                }
            };

            thread.setDaemon(true);
            thread.start();

            indexThread = thread;
        }
        catch(Throwable e)
        {
            try
            {
                rollback();
            }
            catch(Throwable suppressed)
            {
                e.addSuppressed(suppressed);
            }

            throw e;
        }
    }


    /*
     * The merge policy of an index that changes in batches. The segments that the batches add are merged with each
     * other when the policy of Lucene finds it worth, so their number stays bounded however many batches come, but
     * never into a segment larger than the share that a segment has in an index of maxSegments segments: the index
     * so keeps about as many large segments as it is to be searched by in parallel, and the large segments are not
     * written anew for every batch.
     */
    private MergePolicy createChangePolicy(int maxSegments) throws IOException
    {
        long size = 0;

        if(DirectoryReader.indexExists(folder))
            for(SegmentCommitInfo info : SegmentInfos.readLatestCommit(folder))
                size += info.sizeInBytes();

        TieredMergePolicy policy = new TieredMergePolicy();
        policy.setMaxMergedSegmentMB(Math.max(size / (double) maxSegments / (1024 * 1024), minimumMergedSegmentSize));

        return policy;
    }


    /*
     * An index keeps how a field is indexed, and refuses documents indexing it another way. An index made by a version
     * that indexed the fingerprints as text fields is therefore extended by such fields; it gets the fields without
     * the frequencies, the positions and the norms once it is built anew.
     */
    private void selectFingerprintTypes() throws IOException
    {
        substructureType = fingerprintType;
        similarityType = fingerprintType;

        if(!DirectoryReader.indexExists(folder))
            return;

        try(DirectoryReader reader = DirectoryReader.open(folder))
        {
            FieldInfos infos = FieldInfos.getMergedFieldInfos(reader);

            substructureType = getFingerprintType(infos.fieldInfo(Settings.substructureFieldName));
            similarityType = getFingerprintType(infos.fieldInfo(Settings.similarityFieldName));
        }
    }


    private static FieldType getFingerprintType(FieldInfo info)
    {
        if(info == null || info.getIndexOptions() == IndexOptions.NONE)
            return fingerprintType;

        if(info.getIndexOptions() == fingerprintType.indexOptions() && info.omitsNorms() == fingerprintType.omitNorms())
            return fingerprintType;

        FieldType type = new FieldType();
        type.setIndexOptions(info.getIndexOptions());
        type.setTokenized(true);
        type.setOmitNorms(info.omitsNorms());
        type.freeze();

        return type;
    }


    /* the identifier of a row that has none */
    public static final long noId = Long.MIN_VALUE;


    /*
     * Gives the indexer a molecule with the key of its document. An index of an access method takes besides the
     * identifier that the row of the molecule has in its table, if it has one, which the document keeps.
     */
    public String add(long key, long id, byte[] molfile) throws IOException, InterruptedException
    {
        if(exception != null)
            throw new IOException(exception);

        try
        {
            try
            {
                IAtomContainer container = MoleculeCreator.translateMolecule(new String(molfile), true);
                moleculeQueue.put(new IndexItem(key, id, BinaryMoleculeBuilder.asBytes(container, true), null));
            }
            catch(InChIException e)
            {
                String message = "warning: stereo cannot be determined: " + e.getMessage();

                IAtomContainer container = MoleculeCreator.translateMolecule(new String(molfile), false);
                moleculeQueue.put(new IndexItem(key, id, BinaryMoleculeBuilder.asBytes(container, true), message));

                return message;
            }
        }
        catch(Exception e)
        {
            /* an exception without a message would otherwise pass for a molecule that was added */
            String message = e.getMessage() != null ? e.getMessage() : e.toString();

            if(tids)
                documentQueue.put(createErrorDocument(key, id, message));

            return message;
        }

        return null;
    }


    public IndexError[] getErrors()
    {
        return errors.toArray(new IndexError[0]);
    }


    public void delete(long key) throws IOException
    {
        if(tids)
            indexer.deleteDocuments(LongPoint.newExactQuery(Settings.tidFieldName, key));
        else
            indexer.deleteDocuments(IntPoint.newExactQuery(Settings.idFieldName, (int) key));
    }


    /*
     * The marks of a commit of an index of an access method: the generation that the index has by the commit, and a
     * token of the commit. The database keeps the marks of the last commit that it knows of, by which files that do
     * not belong to its state are told, like files restored from another copy or time. Returns null when the commit
     * that the index was opened with has no marks.
     */
    public long[] getCommitMarks()
    {
        HashMap<String, String> data = new HashMap<String, String>();
        Iterable<Map.Entry<String, String>> entries = indexer.getLiveCommitData();

        if(entries != null)
            for(Map.Entry<String, String> entry : entries)
                data.put(entry.getKey(), entry.getValue());

        return readCommitMarks(data);
    }


    public void setCommitMarks(long generation, long token)
    {
        HashMap<String, String> data = new HashMap<String, String>();
        data.put(Settings.generationKey, Long.toString(generation));
        data.put(Settings.tokenKey, Long.toString(token));

        indexer.setLiveCommitData(data.entrySet());
    }


    static long[] readCommitMarks(Map<String, String> data)
    {
        String generation = data.get(Settings.generationKey);
        String token = data.get(Settings.tokenKey);

        if(generation == null || token == null)
            return null;

        return new long[] { Long.parseLong(generation), Long.parseLong(token) };
    }


    /*
     * Removes the documents of the given keys from an index of an access method: the documents of the rows that the
     * table has got rid of.
     */
    public void deleteAll(long[] keys) throws IOException
    {
        indexer.deleteDocuments(LongPoint.newSetQuery(Settings.tidFieldName, keys));
    }


    public void commit(boolean optimize) throws IOException
    {
        stopThreads();

        if(exception != null)
            throw new IOException(exception);

        indexer.forceMerge(segments);

        if(optimize)
            indexer.forceMergeDeletes();

        indexer.commit();
        indexer.close();
        folder.close();
    }


    /*
     * Ends a batch of changes: the changes are committed together with what the policy has merged meanwhile.
     */
    public void commitChanges() throws IOException
    {
        stopThreads();

        if(exception != null)
            throw new IOException(exception);

        indexer.close();
        folder.close();
    }


    public void rollback() throws IOException
    {
        /* the index may be rolled back after a failed begin, which leaves it unopened */
        stopThreads();

        if(indexer != null)
        {
            indexer.rollback();
            indexer.close();
        }

        if(folder != null)
            folder.close();
    }


    private void stopThreads()
    {
        try
        {
            if(documentThreads != null)
            {
                for(int i = 0; i < documentThreads.length; i++)
                    moleculeQueue.put(new IndexItem(Long.MIN_VALUE, noId, null, null));

                for(int i = 0; i < documentThreads.length; i++)
                    if(documentThreads[i] != null)
                        documentThreads[i].join();

                documentThreads = null;
            }

            if(indexThread != null)
            {
                documentQueue.put(new Document());
                indexThread.join();

                indexThread = null;
            }
        }
        catch(InterruptedException e)
        {
        }
    }


    private synchronized void recordException(Throwable e)
    {
        if(exception == null)
            exception = e;
    }


    /*
     * The document of a molecule that is not to be kept in an index: that of a molecule that is searched by itself.
     * Returns null for a molecule that cannot be indexed, which an index leaves out as well.
     */
    static Document createDocument(byte[] molfile)
    {
        Indexer indexer = new Indexer();
        indexer.substructureType = fingerprintType;
        indexer.similarityType = fingerprintType;

        try
        {
            IAtomContainer container;

            try
            {
                container = MoleculeCreator.translateMolecule(new String(molfile), true);
            }
            catch(InChIException e)
            {
                container = MoleculeCreator.translateMolecule(new String(molfile), false);
            }

            return indexer.createDocument(new IndexItem(0, noId, BinaryMoleculeBuilder.asBytes(container, true), null));
        }
        catch(Exception e)
        {
            return null;
        }
    }


    private Document createKeyDocument(long key, long id, String message, String messageKind)
    {
        Document document = new Document();

        if(tids)
        {
            document.add(new LongPoint(Settings.tidFieldName, key));
            document.add(new NumericDocValuesField(Settings.tidFieldName, key));

            if(id != noId)
                document.add(new NumericDocValuesField(Settings.idFieldName, id));

            if(message != null)
            {
                document.add(new StoredField(Settings.messageFieldName, message));
                document.add(new StringField(Settings.messageKindFieldName, messageKind, Field.Store.NO));
            }
        }
        else
        {
            document.add(new IntPoint(Settings.idFieldName, (int) key));
            document.add(new NumericDocValuesField(Settings.idFieldName, key));
        }

        return document;
    }


    /* the document of a row whose molecule cannot be indexed, which has nothing a search looks for */
    private Document createErrorDocument(long key, long id, String message)
    {
        return createKeyDocument(key, id, message, Settings.errorKind);
    }


    private Document createDocument(IndexItem item)
    {
        byte[] binary = item.molecule;
        Document document = createKeyDocument(item.key, item.id, item.message, Settings.warningKind);

        BinaryMolecule molecule = new BinaryMolecule(binary);


        /* substructure index */
        Set<Integer> subFp = IOCBFingerprint.getSubstructureFingerprint(molecule);

        document.add(new BinaryDocValuesField(Settings.substructureFieldName, new BytesRef(binary)));
        document.add(new IntPoint(Settings.substructureFieldName, subFp.size()));
        document.add(new Field(Settings.substructureFieldName, new FingerprintTokenStream(subFp), substructureType));


        /* similarity index */
        List<List<Integer>> simFp = IOCBFingerprint.getSimilarityFingerprint(molecule, Settings.maximumSimilarityDepth);

        byte[] array = new byte[simFp.stream().map(i -> i.size() + 1).reduce(0, Integer::sum) * Integer.BYTES];

        for(int pos = 0, i = 0; i < simFp.size(); i++)
        {
            for(int b = 0; b < Integer.BYTES; b++)
                array[pos++] = (byte) (simFp.get(i).size() >> (8 * b));

            for(int bit : simFp.get(i))
                for(int b = 0; b < Integer.BYTES; b++)
                    array[pos++] = (byte) (bit >> (8 * b));
        }


        Set<Integer> bits = new HashSet<Integer>();

        for(List<Integer> seg : simFp)
            bits.addAll(seg);


        document.add(new Field(Settings.similarityFieldName, new FingerprintTokenStream(bits), similarityType));
        document.add(new BinaryDocValuesField(Settings.similarityFieldName, new BytesRef(array)));

        for(int size = 0, i = 0; i < simFp.size(); i++)
        {
            size += simFp.get(i).size();
            document.add(new IntPoint(Settings.similarityFieldName, size));
            size += SimilarStructureQuery.iterationSizeOffset;
        }

        return document;
    }
}
