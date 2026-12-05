package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.ArrayBlockingQueue;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.Semaphore;
import org.apache.lucene.document.BinaryDocValuesField;
import org.apache.lucene.document.Document;
import org.apache.lucene.document.Field;
import org.apache.lucene.document.FieldType;
import org.apache.lucene.document.IntPoint;
import org.apache.lucene.document.LongPoint;
import org.apache.lucene.document.NumericDocValuesField;
import org.apache.lucene.document.StoredField;
import org.apache.lucene.document.StringField;
import org.apache.lucene.index.CodecReader;
import org.apache.lucene.index.ConcurrentMergeScheduler;
import org.apache.lucene.index.DirectoryReader;
import org.apache.lucene.index.FieldInfo;
import org.apache.lucene.index.FieldInfos;
import org.apache.lucene.index.FilterMergePolicy;
import org.apache.lucene.index.IndexOptions;
import org.apache.lucene.index.IndexWriter;
import org.apache.lucene.index.IndexWriterConfig;
import org.apache.lucene.index.MergePolicy;
import org.apache.lucene.index.MergePolicy.MergeContext;
import org.apache.lucene.index.MergePolicy.MergeSpecification;
import org.apache.lucene.index.MergePolicy.OneMerge;
import org.apache.lucene.index.SegmentCommitInfo;
import org.apache.lucene.index.SegmentInfos;
import org.apache.lucene.index.TieredMergePolicy;
import org.apache.lucene.search.similarities.BooleanSimilarity;
import org.apache.lucene.store.Directory;
import org.apache.lucene.store.FSDirectory;
import org.apache.lucene.util.BytesRef;
import org.openscience.cdk.interfaces.IAtomContainer;
import cz.iocb.sachem.fingerprint.AtomKinds;
import cz.iocb.sachem.fingerprint.IOCBFingerprint;
import cz.iocb.sachem.molecule.BinaryMolecule;
import cz.iocb.sachem.molecule.BinaryMoleculeBuilder;
import cz.iocb.sachem.molecule.InChITools.InChIException;
import cz.iocb.sachem.molecule.MoleculeCreator;



public class Indexer
{
    /* a molecule that waits for its document */
    private static class IndexItem
    {
        private final long key;
        private final long id;
        private final byte[] molfile;

        private IndexItem(long key, long id, byte[] molfile)
        {
            this.key = key;
            this.id = id;
            this.molfile = molfile;
        }
    }


    /*
     * The merge policy of the changes of an index whose files are in the pages of its relation, which writes the
     * segments that a maintenance has selected anew, each by itself, when the writer is told to merge them (forced);
     * the merges as the changes need them are those of the policy it wraps.
     */
    private static final class RelocatingPolicy extends FilterMergePolicy
    {
        private Set<String> selected = Collections.emptySet();


        private RelocatingPolicy(MergePolicy policy)
        {
            super(policy);
        }


        private synchronized void select(Set<String> segments)
        {
            selected = segments;
        }


        @Override
        public synchronized MergeSpecification findForcedMerges(SegmentInfos infos, int maxSegmentCount,
                Map<SegmentCommitInfo, Boolean> segmentsToMerge, MergeContext context) throws IOException
        {
            MergeSpecification merges = new MergeSpecification();

            for(SegmentCommitInfo info : infos)
                if(selected.contains(info.info.name) && segmentsToMerge.containsKey(info) &&
                        !context.getMergingSegments().contains(info))
                    merges.add(new OneMerge(List.of(info)));

            selected = Collections.emptySet();

            return merges.merges.isEmpty() ? null : merges;
        }
    }


    /*
     * What the indexer says about the molecule of a key: a warning about a molecule that is indexed all the same (it
     * begins with "warning:"), or the reason why the molecule is left out.
     */
    public static class Message
    {
        public final long key;
        public final String text;

        private Message(long key, String text)
        {
            this.key = key;
            this.text = text;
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

    /* the molecules that may wait for a thread, for each of the threads */
    private static final int waitingMolecules = 16;

    /*
     * The least that a thread writing into the index may buffer when the buffered documents are limited: so many
     * documents when their number is limited, and so many megabytes when their memory is.
     */
    private static final int minimumWriterDocuments = 250;
    private static final double minimumWriterMegabytes = 4;

    /*
     * The stack of a thread, in bytes. The molecules are parsed by code that recurses, a part of it outside the JVM,
     * so the threads get the stack that the thread giving the molecules, which parsed them once, usually has.
     */
    private static final long stackSize = 8 * 1024 * 1024;

    /* what the queue of the molecules gets for each thread to end it */
    private static final IndexItem end = new IndexItem(Long.MIN_VALUE, Long.MIN_VALUE, null);

    /* the bits of a fingerprint field of a document of a run, whose bits the run keeps */
    private static final int[] noBits = new int[0];

    /*
     * The files of the index: in a directory of the file system, or in the pages of the relation of an index of an
     * access method. A new index of an access method is built in a directory of the file system, whose last commit is
     * copied into the pages of its relation at the end (commitInto).
     */
    private Directory folder;
    private String path;
    private IndexWriter indexer;
    private int segments;

    /* the merge policy of the changes of an index whose files are in the pages of its relation */
    private RelocatingPolicy relocation;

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

    /*
     * Whether the documents get the size of their substructure fingerprint as a point of the field. Nothing reads
     * it, so an index that is built now is without it; an index whose documents have it gets it for its new ones.
     */
    private boolean substructureSized;

    /*
     * A molecule is indexed by one of the threads from its molfile to its document in the index: the thread that
     * gives the molecules only queues them, so an index is built by as many processors as the machine has.
     *
     * The writer of the index takes documents from several threads at once, each of which buffers a segment of its
     * own, and it counts the buffered documents for each of them. So only some of the threads are let to write at a
     * time, and they share the number of the documents that may be buffered: the index keeps in the memory what it
     * was told to, however many threads build it, at the price of segments that are that many times smaller before
     * they are merged.
     */
    private Thread[] threads;
    private ArrayBlockingQueue<IndexItem> queue;
    private Semaphore writers;

    /*
     * An index of an access method that is built anew has no documents to mind and gets none removed, so its
     * threads do not hand their documents to the writer one by one: each collects them into runs, which keep the
     * bits of the fingerprints out of the writer and become segments of the index as wholes (see FingerprintRun).
     * A thread may take so much memory, and so many documents, for a run.
     *
     * A batch of changes that adds documents collects them into runs as well, which end together with the batch and
     * become a single segment of the index together (combined): a batch so adds one segment, which the policy merges
     * with the others, instead of a segment for every thread that the writer has flushed, which were merged with each
     * other and again with the segments of the next batches, writing every document several times.
     */
    private boolean runs;
    private boolean combined;
    private long runBytes;
    private int runDocuments;

    /* the runs that the threads have ended, which become a segment of the index together */
    private final ConcurrentLinkedQueue<FingerprintRun> endedRuns = new ConcurrentLinkedQueue<FingerprintRun>();

    /* the number of the molecules given to the indexer, which a batch of changes that removes documents has none of */
    private long added = 0;

    /* the failure that ends the indexing, and whether the molecules that still wait are to be given up */
    private volatile Throwable exception;
    private volatile boolean abandoned;

    /* what is to be said about the molecules, which is read by the thread that gives them */
    private final ConcurrentLinkedQueue<Message> messages = new ConcurrentLinkedQueue<Message>();


    public void begin(String path, int maxSegments, int bufferedDocs, double bufferSize, boolean tids)
            throws IOException
    {
        this.path = path;
        open(FSDirectory.open(Paths.get(path)), maxSegments, bufferedDocs, bufferSize, tids, false);
    }


    /*
     * Opens an index of an access method for a batch of changes of its rows, which commitChanges ends. Such batches
     * come one after another for as long as the index exists, so the index is not merged into its segments at the end
     * of each, as commit does: the policy below keeps the number of the segments bounded instead.
     */
    public void beginChanges(String path, int maxSegments, int bufferedDocs, double bufferSize) throws IOException
    {
        this.path = path;
        open(FSDirectory.open(Paths.get(path)), maxSegments, bufferedDocs, bufferSize, true, true);
    }


    /*
     * Opens an index of an access method whose files are in the pages of its relation for a batch of changes; the
     * backend gives the handle of the relation and tells whether the pages that earlier changes have given back may be
     * used again (see PageDirectory).
     */
    public void beginChanges(long relation, boolean reuse, int maxSegments, int bufferedDocs, double bufferSize)
            throws IOException
    {
        open(PageDirectory.openForChange(relation, reuse), maxSegments, bufferedDocs, bufferSize, true, true);
    }


    /* whether the files are in the pages of a relation, which the threads write through the thread of the backend */
    private boolean inPages()
    {
        return folder instanceof PageDirectory;
    }


    private void open(Directory directory, int maxSegments, int bufferedDocs, double bufferSize, boolean tids,
            boolean changes) throws IOException
    {
        this.tids = tids;
        folder = directory;

        if(bufferSize <= 0)
            bufferSize = IndexWriterConfig.DISABLE_AUTO_FLUSH;

        try
        {
            selectFingerprintTypes();

            /* the documents of runs index the fingerprints as an index of the current version does */
            boolean current = substructureType == fingerprintType && similarityType == fingerprintType &&
                    !substructureSized;

            runs = tids && (changes ? current : !DirectoryReader.indexExists(folder));
            combined = runs && changes;

            MergePolicy policy = changes ? createChangePolicy(maxSegments) : new BalancedMergePolicy();

            if(changes && inPages())
                policy = relocation = new RelocatingPolicy(policy);

            IndexWriterConfig config = new IndexWriterConfig(null);

            final int cores = Runtime.getRuntime().availableProcessors();

            /*
             * Writing a document takes less than a half of what indexing a molecule takes, so a half of the threads
             * writing at a time does not hold the others. Fewer write when the buffered documents are so limited,
             * by their number or by their memory, that the segments of the threads would be too small to be merged
             * well. The limit of the number is divided among the threads, which the writer counts each apart; the
             * limit of the memory it minds for all of them together.
             */
            int writing = Math.max((cores + 1) / 2, 1);

            if(bufferedDocs > 0)
                writing = Math.max(Math.min(writing, bufferedDocs / minimumWriterDocuments), 1);

            if(bufferSize > 0)
                writing = Math.max(Math.min(writing, (int) (bufferSize / minimumWriterMegabytes)), 1);

            /* the writer takes no limit under two documents */
            config.setMaxBufferedDocs(bufferedDocs > 0 ? Math.max(bufferedDocs / writing, 2) :
                    IndexWriterConfig.DISABLE_AUTO_FLUSH);
            config.setRAMBufferSizeMB(bufferSize);

            /*
             * The segments are merged by threads of their own, as many at once as there are processors: the merges
             * that end a build, one for each segment that the index is to have, run side by side, and the merges of
             * an index that changes do not hold the threads that add its documents. The rate of their writes is not
             * limited, as nothing searches the segments that are being written.
             */
            ConcurrentMergeScheduler scheduler = new ConcurrentMergeScheduler();
            scheduler.setMaxMergesAndThreads(Math.max(maxSegments, cores), cores);
            scheduler.disableAutoIOThrottle();

            config.setMergePolicy(policy);
            config.setSimilarity(new BooleanSimilarity());
            config.setMergeScheduler(scheduler);

            indexer = new IndexWriter(folder, config);
            segments = maxSegments;

            /* the threads share what the index may keep in the memory */
            runBytes = bufferSize > 0 ? (long) (bufferSize * 1024 * 1024 / cores) : Long.MAX_VALUE;
            runDocuments = bufferedDocs > 0 ? Math.max(bufferedDocs / cores, 1) : 0;

            /* a batch of changes, which the backend limits, is kept by the runs whole, up to the limit of a run */
            if(combined)
            {
                runBytes = Long.MAX_VALUE;
                runDocuments = 0;
            }

            queue = new ArrayBlockingQueue<IndexItem>(waitingMolecules * cores);
            writers = new Semaphore(writing);
            threads = new Thread[cores];

            for(int i = 0; i < cores; i++)
            {
                Thread thread = new Thread(null, this::index, "sachem indexer " + (i + 1), stackSize);

                thread.setDaemon(true);
                thread.start();

                threads[i] = thread;
            }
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
     * What a thread does: it takes the molecules that wait, one after another, and indexes them, until it is told to
     * end. After a failure, the molecules are still taken so that the thread giving them does not block.
     */
    private void index()
    {
        FingerprintRun run = runs ? new FingerprintRun(indexer, runBytes, runDocuments) : null;

        while(true)
        {
            try
            {
                IndexItem item = queue.take();

                if(item == end)
                {
                    endRun(run);
                    return;
                }

                if(exception != null || abandoned)
                    continue;

                int[][] fingerprints = run != null ? new int[FingerprintRun.fields.length][] : null;
                Document document = createDocument(item, fingerprints);

                if(document == null)
                    continue;

                if(run != null)
                {
                    run.add(document, fingerprints);
                    continue;
                }

                writers.acquireUninterruptibly();

                try
                {
                    indexer.addDocument(document);
                }
                finally
                {
                    writers.release();
                }
            }
            catch(Throwable e)
            {
                recordException(e);
            }
        }
    }


    /*
     * Writes the last run of a thread into the index, or keeps it for the segment of the runs of a batch of changes,
     * or gives it up when the indexing has failed or is given up.
     */
    private void endRun(FingerprintRun run)
    {
        if(run == null)
            return;

        try
        {
            if(exception != null || abandoned)
                run.discard();
            else if(!combined)
                run.flush();
            else if(run.isEmpty())
                run.discard();
            else
                endedRuns.add(run);
        }
        catch(Throwable e)
        {
            recordException(e);
        }
    }


    /* writes the runs that the threads have ended into the index as one segment */
    private void addEndedRuns() throws IOException
    {
        try
        {
            ArrayList<CodecReader> readers = new ArrayList<CodecReader>();

            for(FingerprintRun run : endedRuns)
                readers.add(run.read());

            if(!readers.isEmpty())
                indexer.addIndexes(readers.toArray(new CodecReader[0]));
        }
        finally
        {
            discardEndedRuns();
        }
    }


    /* gives up the runs that the threads have ended */
    private void discardEndedRuns() throws IOException
    {
        IOException failure = null;

        for(FingerprintRun run = endedRuns.poll(); run != null; run = endedRuns.poll())
        {
            try
            {
                run.discard();
            }
            catch(IOException e)
            {
                if(failure == null)
                    failure = e;
            }
        }

        if(failure != null)
            throw failure;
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
     * the frequencies, the positions and the norms once it is built anew. So it is with the sizes of the
     * substructure fingerprints, which the documents of an older version have as points.
     */
    private void selectFingerprintTypes() throws IOException
    {
        substructureType = fingerprintType;
        similarityType = fingerprintType;
        substructureSized = false;

        if(!DirectoryReader.indexExists(folder))
            return;

        try(DirectoryReader reader = DirectoryReader.open(folder))
        {
            FieldInfos infos = FieldInfos.getMergedFieldInfos(reader);

            FieldInfo substructure = infos.fieldInfo(Settings.substructureFieldName);

            substructureType = getFingerprintType(substructure);
            similarityType = getFingerprintType(infos.fieldInfo(Settings.similarityFieldName));
            substructureSized = substructure != null && substructure.getPointDimensionCount() > 0;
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
     *
     * The molecule is indexed by another thread, so what the indexer has to say about it is known only later. Returns
     * whether there is something to be read about the molecules given so far (getMessages).
     */
    public boolean add(long key, long id, byte[] molfile) throws IOException, InterruptedException
    {
        if(exception != null)
            throw new IOException(exception);

        IndexItem item = new IndexItem(key, id, molfile);
        added++;

        if(inPages())
        {
            /* the threads may wait for the thread of the backend to write their segments */
            boolean[] queued = new boolean[] { false };

            BackendThread.serve();
            BackendThread.await(() -> exception != null || (queued[0] = queue.offer(item)));

            if(!queued[0])
                throw new IOException(exception);
        }
        else
        {
            queue.put(item);
        }

        return !messages.isEmpty();
    }


    /*
     * What the indexer has said about the molecules since the method was called last. Everything is said once the
     * changes are committed.
     */
    public Message[] getMessages()
    {
        ArrayList<Message> result = new ArrayList<Message>();

        for(Message message = messages.poll(); message != null; message = messages.poll())
            result.add(message);

        return result.toArray(new Message[0]);
    }


    public void delete(long key) throws IOException
    {
        checkNoRuns();

        if(tids)
            indexer.deleteDocuments(LongPoint.newExactQuery(Settings.tidFieldName, key));
        else
            indexer.deleteDocuments(IntPoint.newExactQuery(Settings.idFieldName, (int) key));
    }


    /*
     * Maintains the pages of the relation of an index of an access method, as a batch of changes that neither adds nor
     * removes documents: the segments that keep the relation larger than its files need are written anew nearer to
     * its start (see PageDirectory.selectRelocated). Returns whether the batch is to be committed: when it has written
     * segments, or when a commit would let the end of the relation be cut off.
     */
    public boolean maintain() throws IOException
    {
        if(!inPages())
            return false;

        PageDirectory pages = (PageDirectory) folder;
        Set<String> relocated = pages.selectRelocated();

        if(relocated.isEmpty())
        {
            if(pages.canLowerEnd())
                return true;

            /*
             * Pages still marked are used again once a transaction with their mark or a later one ends: the vacuum
             * takes an identifier, so that the next maintenance can use them even when nothing else takes one.
             */
            if(pages.hasMarked())
                BackendThread.call(() -> {
                    RelationPages.assignTransaction();
                    return null;
                });

            return false;
        }

        relocation.select(relocated);

        BackendThread.runIO(() -> {
            indexer.forceMerge(Integer.MAX_VALUE);
            return null;
        });

        return true;
    }


    /*
     * Removes the documents of the given keys from an index of an access method: the documents of the rows that the
     * table has got rid of.
     */
    public void deleteAll(long[] keys) throws IOException
    {
        checkNoRuns();

        if(inPages())
        {
            BackendThread.runIO(() -> {
                indexer.deleteDocuments(LongPoint.newSetQuery(Settings.tidFieldName, keys));
                return null;
            });
        }
        else
        {
            indexer.deleteDocuments(LongPoint.newSetQuery(Settings.tidFieldName, keys));
        }
    }


    /*
     * The documents of the runs of the threads are not in the index yet, so a removal would miss them: a batch of
     * changes either adds documents or removes them.
     */
    private void checkNoRuns() throws IOException
    {
        if(runs && !combined)
            throw new IOException("documents cannot be removed from an index that is being built");

        if(combined && added > 0)
            throw new IOException("documents cannot be removed by a batch of changes that adds documents");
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
     * Ends the build of a new index of an access method, which was built in a directory of the file system: the last
     * commit of the directory is copied into the pages of the relation of the given handle, which have nothing else,
     * and committed there. The thread of the backend copies the files, as nothing else is done meanwhile.
     */
    public void commitInto(long relation) throws IOException
    {
        commit(false);

        PageDirectory pages = PageDirectory.openForChange(relation, false);

        try(FSDirectory source = FSDirectory.open(Paths.get(path)))
        {
            pages.copyCommit(source);
        }

        pages.publish();
        pages.close();
    }


    /*
     * Ends a batch of changes: the changes are committed together with what the policy has merged meanwhile.
     */
    public void commitChanges() throws IOException
    {
        if(inPages())
        {
            BackendThread.runIO(() -> {
                closeChanges();
                return null;
            });

            ((PageDirectory) folder).publish();
            folder.close();
            return;
        }

        closeChanges();
        folder.close();
    }


    private void closeChanges() throws IOException
    {
        stopThreads();

        if(exception != null)
            throw new IOException(exception);

        addEndedRuns();
        indexer.close();
    }


    public void rollback() throws IOException
    {
        if(inPages())
        {
            BackendThread.runIO(() -> {
                rollbackWriter();
                return null;
            });
        }
        else
        {
            rollbackWriter();
        }

        if(folder != null)
            folder.close();
    }


    private void rollbackWriter() throws IOException
    {
        /* the index may be rolled back after a failed begin, which leaves it unopened */
        abandoned = true;
        stopThreads();
        discardEndedRuns();

        if(indexer != null)
        {
            indexer.rollback();
            indexer.close();
        }
    }


    private void stopThreads()
    {
        try
        {
            if(threads != null)
            {
                for(int i = 0; i < threads.length; i++)
                    if(threads[i] != null)
                        queue.put(end);

                for(int i = 0; i < threads.length; i++)
                    if(threads[i] != null)
                        threads[i].join();

                threads = null;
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

        return indexer.createDocument(new IndexItem(0, noId, molfile), null);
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


    /*
     * Makes the document of a molecule from its molfile, and notes what is to be said about the molecule. A molecule
     * that cannot be indexed is left out: an index of an access method gets the document that says why, any other
     * index gets none (null is returned).
     */
    private Document createDocument(IndexItem item, int[][] fingerprints)
    {
        String error;

        try
        {
            String warning = null;
            IAtomContainer container;

            try
            {
                container = MoleculeCreator.translateMolecule(new String(item.molfile), true);
            }
            catch(InChIException e)
            {
                warning = "warning: stereo cannot be determined: " + e.getMessage();
                container = MoleculeCreator.translateMolecule(new String(item.molfile), false);
            }

            byte[] binary = BinaryMoleculeBuilder.asBytes(container, true);

            try
            {
                Document document = createDocument(item.key, item.id, binary, warning, fingerprints);

                if(warning != null)
                    messages.add(new Message(item.key, warning));

                return document;
            }
            catch(Exception e)
            {
                error = e.toString();
            }
        }
        catch(Exception e)
        {
            /* a reason is never empty: an exception without a message gives its name */
            error = e.getMessage() != null ? e.getMessage() : e.toString();
        }

        messages.add(new Message(item.key, error));

        return tids ? createErrorDocument(item.key, item.id, error) : null;
    }


    /*
     * The document of a molecule. When a place for the fingerprints is given, the bits of the substructure and of the
     * similarity fingerprint are put there, in the order of the fields of a run, and the fields of the document have
     * no terms: the document is one of a run then.
     */
    private Document createDocument(long key, long id, byte[] binary, String warning, int[][] fingerprints)
    {
        Document document = createKeyDocument(key, id, warning, Settings.warningKind);

        BinaryMolecule molecule = new BinaryMolecule(binary);


        /* substructure index */
        int[] subFp = IOCBFingerprint.getSubstructureFingerprint(molecule);

        document.add(new BinaryDocValuesField(Settings.substructureFieldName, new BytesRef(binary)));

        if(substructureSized)
            document.add(new IntPoint(Settings.substructureFieldName, subFp.length));

        document.add(new Field(Settings.substructureFieldName,
                new FingerprintTokenStream(fingerprints == null ? subFp : noBits), substructureType));

        /*
         * The kinds of the atoms, of the molecule as a matcher of a pattern takes it: with the charges of its atoms;
         * and the marks of the molecule. A molecule that has no kind has no mark either, so that the molecules that
         * have the field are those that have kinds.
         */
        BinaryMolecule kindMolecule = new BinaryMolecule(binary, null, false, true, false, false, true, false, false,
                false, false);
        int[] kinds = AtomKinds.getKinds(kindMolecule);

        if(kinds.length > 0)
        {
            int[] marks = AtomKinds.getMarks(kindMolecule);
            int count = kinds.length;

            kinds = Arrays.copyOf(kinds, count + marks.length);
            System.arraycopy(marks, 0, kinds, count, marks.length);
        }

        document.add(new Field(Settings.atomKindFieldName, new FingerprintTokenStream(kinds), fingerprintType));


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

        int[] simBits = new int[bits.size()];
        int count = 0;

        for(int bit : bits)
            simBits[count++] = bit;


        document.add(new Field(Settings.similarityFieldName,
                new FingerprintTokenStream(fingerprints == null ? simBits : noBits), similarityType));
        document.add(new BinaryDocValuesField(Settings.similarityFieldName, new BytesRef(array)));

        for(int size = 0, i = 0; i < simFp.size(); i++)
        {
            size += simFp.get(i).size();
            document.add(new IntPoint(Settings.similarityFieldName, size));
            size += SimilarStructureQuery.iterationSizeOffset;
        }

        if(fingerprints != null)
        {
            fingerprints[0] = subFp;
            fingerprints[1] = simBits;
        }

        return document;
    }
}
