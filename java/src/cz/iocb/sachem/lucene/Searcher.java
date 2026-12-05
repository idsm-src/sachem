package cz.iocb.sachem.lucene;

import static java.nio.file.StandardWatchEventKinds.ENTRY_DELETE;
import static java.nio.file.StandardWatchEventKinds.OVERFLOW;
import java.io.IOException;
import java.nio.file.ClosedWatchServiceException;
import java.nio.file.FileSystems;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.WatchEvent;
import java.nio.file.WatchKey;
import java.nio.file.WatchService;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.ThreadFactory;
import java.util.concurrent.TimeoutException;
import java.util.concurrent.locks.ReentrantReadWriteLock;
import org.apache.lucene.document.Document;
import org.apache.lucene.document.LongPoint;
import org.apache.lucene.document.NumericDocValuesField;
import org.apache.lucene.index.DirectoryReader;
import org.apache.lucene.index.DocValues;
import org.apache.lucene.index.IndexWriter;
import org.apache.lucene.index.IndexWriterConfig;
import org.apache.lucene.index.LeafReader;
import org.apache.lucene.index.LeafReaderContext;
import org.apache.lucene.index.NumericDocValues;
import org.apache.lucene.index.PostingsEnum;
import org.apache.lucene.index.StoredFields;
import org.apache.lucene.index.Terms;
import org.apache.lucene.index.TermsEnum;
import org.apache.lucene.search.BooleanClause;
import org.apache.lucene.search.BooleanQuery;
import org.apache.lucene.search.DocIdSetIterator;
import org.apache.lucene.search.IndexOrDocValuesQuery;
import org.apache.lucene.search.IndexSearcher;
import org.apache.lucene.search.Query;
import org.apache.lucene.search.similarities.BooleanSimilarity;
import org.apache.lucene.store.ByteBuffersDirectory;
import org.apache.lucene.store.Directory;
import org.apache.lucene.store.FSDirectory;
import org.apache.lucene.util.Bits;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtomContainer;
import cz.iocb.sachem.fingerprint.IOCBFingerprint;
import cz.iocb.sachem.molecule.AromaticityMode;
import cz.iocb.sachem.molecule.BinaryMolecule;
import cz.iocb.sachem.molecule.BinaryMoleculeBuilder;
import cz.iocb.sachem.molecule.ChargeMode;
import cz.iocb.sachem.molecule.IsotopeMode;
import cz.iocb.sachem.molecule.MoleculeCreator;
import cz.iocb.sachem.molecule.RadicalMode;
import cz.iocb.sachem.molecule.SearchMode;
import cz.iocb.sachem.molecule.StereoMode;
import cz.iocb.sachem.molecule.TautomerMode;



public class Searcher
{
    private static ThreadFactory threadFactory = new ThreadFactory()
    {
        @Override
        public Thread newThread(Runnable r)
        {
            Thread t = Executors.defaultThreadFactory().newThread(r);
            t.setDaemon(true);
            return t;
        }
    };

    /*
     * What a search returns of the documents that it finds: their keys, or, of an index of an access method, the
     * identifiers that the documents of the rows keep, alone or together with the addresses of the rows.
     */
    public static final int KEYS = 0;
    public static final int IDENTIFIERS = 1;
    public static final int ROWS = 2;

    /*
     * A search is worth probing when the query is estimated to find at least so many times more rows than the probe is
     * to find, and a probe searches at least and at most such parts of the table.
     */
    private static final double probeFactor = 4;
    private static final double minProbePart = 1.0 / 1024;
    private static final double maxProbePart = 1.0 / 32;

    private static HashMap<String, Searcher> instances = new HashMap<String, Searcher>();

    private static String lastSubstructureKey = null;
    private static SubstructureQuery lastSubstructureQuery = null;
    private static String lastSimilarityKey = null;
    private static SimilarStructureQuery lastSimilarityQuery = null;

    /*
     * The searches hold the read lock, whereas opening another version and closing the reader of a version whose
     * directory was deleted (by the watcher thread) hold the write lock, so that no reader is closed under a search.
     */
    /* the least number of the molecules of a part of a segment that is searched by a task of its own */
    private static final int partSize = 25000;

    private final ReentrantReadWriteLock lock = new ReentrantReadWriteLock();

    /*
     * The files of an index of an access method are in the pages of its relation, which the handle that the backend
     * gives for the relation tells; those of the other indexes are in a directory of the path.
     */
    private Path path;
    private long relation;
    private String keyField;
    private long generation;
    private Directory folder;
    private IndexSearcher searcher;
    private ExecutorService executor;
    private Thread watcher;
    private int threadCount;


    /*
     * The searcher of an index whose files are in the directory of the path, an index of the configuration. The
     * documents of an index of an access method are keyed by the addresses of the rows of its table (tids), those of
     * the other indexes by the identifiers of the compounds; the searches return the keys of the found documents.
     *
     * The files of an index that change in place are told to have changed by the generation: a searcher asked for
     * another generation than the one it has takes the changes over. The indexes of the configuration get a new
     * directory with every change, so their generation stays the same.
     */
    public static Searcher get(String name, String path, int threads, boolean tids, long generation)
            throws IOException
    {
        Searcher searcher = instances.get(name);

        if(searcher == null)
        {
            searcher = new Searcher();
            instances.put(name, searcher);
        }

        searcher.configure(path, threads, tids ? Settings.tidFieldName : Settings.idFieldName, generation);

        return searcher;
    }


    /*
     * The searcher of an index of an access method, whose files are in the pages of its relation: the backend gives the
     * handle of the relation, which changes when the relation gets other files (REINDEX), and the generation of the
     * files that the meta page has, of which the searcher takes the changes over when it has an older one. The threads
     * of the searches read the pages from the files of the relation mapped into memory, by themselves.
     */
    public static Searcher get(String name, long relation, int threads, long generation) throws IOException
    {
        closeUnused();
        PageDirectory.releaseDropped();

        Searcher searcher = instances.get(name);

        if(searcher == null)
        {
            searcher = new Searcher();
            instances.put(name, searcher);
        }

        searcher.configure(relation, threads, generation);

        return searcher;
    }


    /*
     * Closes the searchers of the indexes of an access method whose relations no longer have the files that they read:
     * an index built anew by REINDEX CONCURRENTLY, or dropped, leaves its searcher unused, which would keep its threads
     * and the mappings of the files, and so their space on the disk, as long as the backend runs (see
     * PageDirectory.releaseDropped).
     */
    private static void closeUnused() throws IOException
    {
        Iterator<Searcher> iterator = instances.values().iterator();

        while(iterator.hasNext())
        {
            Searcher searcher = iterator.next();

            if(searcher.relation == 0 || RelationPages.isLive(searcher.relation))
                continue;

            searcher.lock.writeLock().lock();

            try
            {
                searcher.close();
            }
            finally
            {
                searcher.lock.writeLock().unlock();
            }

            iterator.remove();
        }
    }


    private void configure(long newRelation, int newThreadCount, long newGeneration) throws IOException
    {
        if(newThreadCount <= 1)
            newThreadCount = 0;

        lock.writeLock().lock();

        try
        {
            keyField = Settings.tidFieldName;

            if(searcher != null && path == null && relation == newRelation && threadCount == newThreadCount)
            {
                if(generation != newGeneration)
                    refresh(newGeneration);

                return;
            }

            close();

            /* the state is set only once everything is open, so that the next search tries a failed open again */
            PageDirectory newFolder = PageDirectory.open(newRelation);
            ExecutorService newExecutor = null;

            try
            {
                if(newThreadCount > 1)
                    newExecutor = Executors.newFixedThreadPool(newThreadCount, threadFactory);

                IndexSearcher newSearcher = createSearcher(DirectoryReader.open(newFolder), newExecutor,
                        newThreadCount);

                folder = newFolder;
                executor = newExecutor;
                searcher = newSearcher;
                relation = newRelation;
                threadCount = newThreadCount;
                generation = newFolder.getGeneration();
            }
            catch(Throwable e)
            {
                if(newExecutor != null)
                    newExecutor.shutdown();

                newFolder.close();
                throw e;
            }
        }
        finally
        {
            lock.writeLock().unlock();
        }
    }


    private void configure(String newPathName, int newThreadCount, String newKeyField, long newGeneration)
            throws IOException
    {
        Path newPath = Paths.get(newPathName);

        if(newThreadCount <= 1)
            newThreadCount = 0;

        lock.writeLock().lock();

        try
        {
            keyField = newKeyField;

            if(searcher != null && newPath.equals(path) && threadCount == newThreadCount)
            {
                if(generation != newGeneration)
                    refresh(newGeneration);

                return;
            }

            close();

            /* the state is set only once everything is open, so that the next search tries a failed open again */
            Directory newFolder = FSDirectory.open(newPath);
            ExecutorService newExecutor = null;

            try
            {
                if(newThreadCount > 1)
                    newExecutor = Executors.newFixedThreadPool(newThreadCount, threadFactory);

                IndexSearcher newSearcher = createSearcher(DirectoryReader.open(newFolder), newExecutor,
                        newThreadCount);

                folder = newFolder;
                executor = newExecutor;
                searcher = newSearcher;
                path = newPath;
                threadCount = newThreadCount;
                generation = newGeneration;
            }
            catch(Throwable e)
            {
                if(newExecutor != null)
                    newExecutor.shutdown();

                newFolder.close();
                throw e;
            }

            watcher = createWatcher(newPath);
            watcher.start();
        }
        finally
        {
            lock.writeLock().unlock();
        }
    }


    private static IndexSearcher createSearcher(DirectoryReader reader, ExecutorService executor, int threads)
    {
        IndexSearcher searcher = new IndexSearcher(reader, executor)
        {
            /*
             * Every segment is searched by a task of its own. By default, segments of up to 250000 molecules are
             * joined into one task, by which an index of smaller segments is searched by fewer threads than it has
             * segments and threads.
             *
             * A segment that has more molecules than a thread would have, were the molecules of the index shared
             * out among the threads evenly, is searched in parts of no more molecules than that, each by a task of
             * its own: so an index of fewer segments than threads, or one with a segment much larger than the
             * others, is searched by all the threads as well. A part is not made smaller than partSize, as every
             * task looks the features of the query up in its segment for itself.
             */
            @Override
            protected LeafSlice[] slices(List<LeafReaderContext> leaves)
            {
                long molecules = 0;

                for(LeafReaderContext leaf : leaves)
                    molecules += leaf.reader().maxDoc();

                if(threads <= 1 || molecules <= partSize)
                    return slices(leaves, Integer.MAX_VALUE, 1, false);

                return slices(leaves, (int) Math.max((molecules + threads - 1) / threads, partSize), 1, true);
            }
        };

        searcher.setSimilarity(new BooleanSimilarity());

        return searcher;
    }


    /*
     * Takes over the changes that the files of the index have got since they were opened; the segments that have not
     * changed stay open. Called with the write lock held.
     */
    private void refresh(long newGeneration) throws IOException
    {
        if(folder instanceof PageDirectory)
            ((PageDirectory) folder).refresh();

        DirectoryReader reader = (DirectoryReader) searcher.getIndexReader();
        DirectoryReader changed = DirectoryReader.openIfChanged(reader);

        if(changed != null)
        {
            searcher = createSearcher(changed, executor, threadCount);
            reader.close();
        }

        generation = folder instanceof PageDirectory ? ((PageDirectory) folder).getGeneration() : newGeneration;
    }


    private Thread createWatcher(Path watchedPath)
    {
        Thread thread = new Thread()
        {
            @Override
            public void run()
            {
                try(WatchService service = FileSystems.getDefault().newWatchService())
                {
                    watchedPath.getParent().register(service, ENTRY_DELETE);

                    while(true)
                    {
                        WatchKey key = service.take();

                        for(WatchEvent<?> event : key.pollEvents())
                        {
                            if(event.kind() != OVERFLOW && event.context().equals(watchedPath.getFileName()))
                            {
                                closeDeleted(this);
                                return;
                            }
                        }

                        if(!key.reset())
                            return;
                    }
                }
                catch(IOException e)
                {
                    e.printStackTrace();
                }
                catch(InterruptedException | ClosedWatchServiceException e)
                {
                }
            }
        };

        thread.setDaemon(true);

        return thread;
    }


    /* closes the index whose directory the calling watcher has seen deleted, unless another one was opened since */
    private void closeDeleted(Thread caller)
    {
        lock.writeLock().lock();

        try
        {
            if(watcher == caller)
                close();
        }
        catch(IOException e)
        {
            e.printStackTrace();
        }
        finally
        {
            lock.writeLock().unlock();
        }
    }


    private IndexSearcher getSearcher() throws IOException
    {
        if(searcher == null)
            throw new IOException("the files of the index were deleted");

        return searcher;
    }


    /* what the indexer has said about the molecules of rows, with the addresses of the rows */
    public static class Messages
    {
        public final long[] tids;
        public final String[] messages;

        private Messages(long[] tids, String[] messages)
        {
            this.tids = tids;
            this.messages = messages;
        }
    }


    /*
     * Lists what the indexer has said about the molecules of the rows that an index of an access method has: the
     * warnings about indexed molecules and the errors of the molecules that the index leaves out.
     */
    public Messages messages() throws IOException
    {
        lock.readLock().lock();

        try
        {
            ArrayList<Long> tids = new ArrayList<Long>();
            ArrayList<String> messages = new ArrayList<String>();

            for(LeafReaderContext context : getSearcher().getIndexReader().leaves())
            {
                LeafReader reader = context.reader();
                Terms kinds = reader.terms(Settings.messageKindFieldName);

                if(kinds == null)
                    continue;

                Bits live = reader.getLiveDocs();
                StoredFields stored = reader.storedFields();
                TermsEnum kind = kinds.iterator();

                while(kind.next() != null)
                {
                    NumericDocValues values = DocValues.getNumeric(reader, Settings.tidFieldName);
                    PostingsEnum docs = kind.postings(null, PostingsEnum.NONE);

                    for(int doc = docs.nextDoc(); doc != DocIdSetIterator.NO_MORE_DOCS; doc = docs.nextDoc())
                    {
                        if(live != null && !live.get(doc) || !values.advanceExact(doc))
                            continue;

                        tids.add(values.longValue());
                        messages.add(stored.document(doc).get(Settings.messageFieldName));
                    }
                }
            }

            long[] array = new long[tids.size()];

            for(int i = 0; i < array.length; i++)
                array[i] = tids.get(i);

            return new Messages(array, messages.toArray(new String[0]));
        }
        finally
        {
            lock.readLock().unlock();
        }
    }


    public int indexSize() throws IOException
    {
        lock.readLock().lock();

        try
        {
            return getSearcher().getIndexReader().numDocs();
        }
        finally
        {
            lock.readLock().unlock();
        }
    }


    /*
     * Runs a query and returns the n best hits, all hits ordered from the best one, or all hits as they are found.
     * The hits have the keys of their documents. An index of an access method can be asked for the identifiers that
     * the documents of its rows keep instead, by which hits of one score are ordered then, like in the other indexes,
     * and for the addresses of the rows together with them.
     */
    private SearchResult search(Query query, String name, int n, boolean sort, int output) throws IOException
    {
        if(n == 0)
            return new SearchResult(name);

        String key = output == KEYS ? keyField : Settings.idFieldName;
        String tid = output == ROWS ? Settings.tidFieldName : null;

        lock.readLock().lock();

        try
        {
            if(n >= 0)
                return getSearcher().search(query, new TopResultCollectorManager(name, key, tid, n));
            else if(sort)
                return getSearcher().search(query, new SortedResultCollectorManager(name, key, tid));
            else
                return getSearcher().search(query, new ResultCollectorManager(name, key, tid));
        }
        finally
        {
            lock.readLock().unlock();
        }
    }


    /*
     * The substructure query of the given arguments. The last one is kept: the planner of the database asks for an
     * estimate of a query right before the query is searched, and reading the molecule of a query takes as long as
     * the search of a selective one.
     */
    private static SubstructureQuery getSubstructureQuery(byte[] molecule, SearchMode searchMode,
            ChargeMode chargeMode, IsotopeMode isotopeMode, RadicalMode radicalMode, StereoMode stereoMode,
            AromaticityMode aromaticityMode, TautomerMode tautomerMode, long matchingLimit)
            throws IOException, CDKException, TimeoutException
    {
        String text = new String(molecule);
        String key = searchMode + " " + chargeMode + " " + isotopeMode + " " + radicalMode + " " + stereoMode + " "
                + aromaticityMode + " " + tautomerMode + " " + matchingLimit + " " + text;

        if(!key.equals(lastSubstructureKey))
        {
            lastSubstructureKey = null;
            lastSubstructureQuery = new SubstructureQuery(Settings.substructureFieldName, text, searchMode, chargeMode,
                    isotopeMode, radicalMode, stereoMode, aromaticityMode, tautomerMode, matchingLimit);
            lastSubstructureKey = key;
        }

        return lastSubstructureQuery;
    }


    /*
     * Searches the index for the molecules that have the given substructure.
     *
     * A search of an index of an access method may be asked to probe first: who reads the result may be content with
     * its first rows, like a query with a limit, and searching the whole index for them would be a waste. Given the
     * number of rows to probe for and the number of the pages of the table, a query that is estimated to find many
     * times more rows is searched only at the start of the table, in such a part of its pages in which it is
     * estimated to find that number of rows. The result says which addresses it covers; the rows of the others are
     * found by a search that does not probe.
     */
    public SearchResult subsearch(byte[] molecule, int n, boolean sort, SearchMode searchMode, ChargeMode chargeMode,
            IsotopeMode isotopeMode, RadicalMode radicalMode, StereoMode stereoMode, AromaticityMode aromaticityMode,
            TautomerMode tautomerMode, long matchingLimit, int output, long probe, long pages)
            throws IOException, CDKException, TimeoutException
    {
        SubstructureQuery query = getSubstructureQuery(molecule, searchMode, chargeMode, isotopeMode, radicalMode,
                stereoMode, aromaticityMode, tautomerMode, matchingLimit);

        if(probe <= 0 || pages <= 0)
            return search(query, query.name, n, sort, output);

        lock.readLock().lock();

        try
        {
            IndexSearcher index = getSearcher();
            double found = query.estimate(index) * index.getIndexReader().numDocs();

            if(found < probeFactor * probe)
                return search(query, query.name, n, sort, output);

            double part = Math.min(Math.max(probe / found, minProbePart), maxProbePart);
            long bound = ((long) (pages * part) + 1) << 16;

            Query range = new IndexOrDocValuesQuery(
                    LongPoint.newRangeQuery(Settings.tidFieldName, Long.MIN_VALUE, bound - 1),
                    NumericDocValuesField.newSlowRangeQuery(Settings.tidFieldName, Long.MIN_VALUE, bound - 1));

            BooleanQuery.Builder builder = new BooleanQuery.Builder();
            builder.add(query, BooleanClause.Occur.MUST);
            builder.add(range, BooleanClause.Occur.FILTER);

            SearchResult result = search(builder.build(), query.name, n, sort, output);
            result.covered = bound;

            return result;
        }
        finally
        {
            lock.readLock().unlock();
        }
    }


    /*
     * Estimates the number of the molecules that a substructure query finds in the index, for the planner of the
     * database: by the candidates of the query, some of which are matched with it (see SubstructureQuery.estimate).
     * Returns -1 when it cannot tell, like for a query that cannot be read, which the search itself reports then.
     */
    public long subestimate(byte[] molecule, SearchMode searchMode, ChargeMode chargeMode, IsotopeMode isotopeMode,
            RadicalMode radicalMode, StereoMode stereoMode, AromaticityMode aromaticityMode, TautomerMode tautomerMode,
            long matchingLimit)
    {
        try
        {
            SubstructureQuery query = getSubstructureQuery(molecule, searchMode, chargeMode, isotopeMode, radicalMode,
                    stereoMode, aromaticityMode, tautomerMode, matchingLimit);

            lock.readLock().lock();

            try
            {
                IndexSearcher index = getSearcher();

                return Math.round(query.estimate(index) * index.getIndexReader().numDocs());
            }
            finally
            {
                lock.readLock().unlock();
            }
        }
        catch(Exception e)
        {
            return -1;
        }
    }


    /*
     * The similarity query of the given arguments. The last one is kept, as the last substructure query is: the
     * planner of the database asks for an estimate of a query right before the query is searched.
     */
    private static SimilarStructureQuery getSimilarityQuery(byte[] molecule, float threshold, int depth,
            AromaticityMode aromaticityMode, TautomerMode tautomerMode)
            throws IOException, CDKException, TimeoutException
    {
        String text = new String(molecule);
        String key = threshold + " " + depth + " " + aromaticityMode + " " + tautomerMode + " " + text;

        if(!key.equals(lastSimilarityKey))
        {
            lastSimilarityKey = null;
            lastSimilarityQuery = new SimilarStructureQuery(Settings.similarityFieldName, text, threshold, depth,
                    aromaticityMode, tautomerMode);
            lastSimilarityKey = key;
        }

        return lastSimilarityQuery;
    }


    public SearchResult simsearch(byte[] molecule, int n, boolean sort, float threshold, int depth,
            AromaticityMode aromaticityMode, TautomerMode tautomerMode, int output)
            throws IOException, CDKException, TimeoutException
    {
        SimilarStructureQuery query = getSimilarityQuery(molecule, threshold, depth, aromaticityMode, tautomerMode);

        return search(query, query.name, n, sort, output);
    }


    /*
     * Estimates the number of the molecules that a similarity query finds in the index, for the planner of the
     * database, by a sample of the molecules. Returns -1 when it cannot tell, like for a query that cannot be read,
     * which the search itself reports then.
     */
    public long simestimate(byte[] molecule, float threshold, int depth, AromaticityMode aromaticityMode,
            TautomerMode tautomerMode)
    {
        try
        {
            SimilarStructureQuery query = getSimilarityQuery(molecule, threshold, depth, aromaticityMode,
                    tautomerMode);

            lock.readLock().lock();

            try
            {
                IndexSearcher index = getSearcher();

                return Math.round(query.estimate(index) * index.getIndexReader().numDocs());
            }
            finally
            {
                lock.readLock().unlock();
            }
        }
        catch(Exception e)
        {
            return -1;
        }
    }


    /*
     * Searches a single molecule instead of an index, as an index holding just that molecule would be searched: the
     * result has the molecule or nothing. A molecule that cannot be indexed is not found, as it is in no index.
     */
    private static SearchResult match(byte[] molfile, Query query, String name) throws IOException
    {
        Document document = Indexer.createDocument(molfile);

        if(document == null)
            return new SearchResult(name);

        try(ByteBuffersDirectory memory = new ByteBuffersDirectory())
        {
            IndexWriterConfig config = new IndexWriterConfig(null);
            config.setSimilarity(new BooleanSimilarity());

            try(IndexWriter writer = new IndexWriter(memory, config))
            {
                writer.addDocument(document);
            }

            try(DirectoryReader reader = DirectoryReader.open(memory))
            {
                return createSearcher(reader, null, 0).search(query,
                        new ResultCollectorManager(name, Settings.idFieldName, null));
            }
        }
    }


    public static SearchResult submatch(byte[] molfile, byte[] molecule, SearchMode searchMode, ChargeMode chargeMode,
            IsotopeMode isotopeMode, RadicalMode radicalMode, StereoMode stereoMode, AromaticityMode aromaticityMode,
            TautomerMode tautomerMode, long matchingLimit) throws IOException, CDKException, TimeoutException
    {
        SubstructureQuery query = getSubstructureQuery(molecule, searchMode, chargeMode, isotopeMode, radicalMode,
                stereoMode, aromaticityMode, tautomerMode, matchingLimit);

        return match(molfile, query, query.name);
    }


    public static SearchResult simmatch(byte[] molfile, byte[] molecule, float threshold, int depth,
            AromaticityMode aromaticityMode, TautomerMode tautomerMode)
            throws IOException, CDKException, TimeoutException
    {
        SimilarStructureQuery query = new SimilarStructureQuery(Settings.similarityFieldName, new String(molecule),
                threshold, depth, aromaticityMode, tautomerMode);

        return match(molfile, query, query.name);
    }


    public static float similarity(byte[] mol1, byte[] mol2, int depth, AromaticityMode aromaticityMode)
            throws CDKException, IOException
    {
        IAtomContainer molecule1 = MoleculeCreator.translateMolecule(new String(mol1), aromaticityMode, false);
        IAtomContainer molecule2 = MoleculeCreator.translateMolecule(new String(mol2), aromaticityMode, false);

        BinaryMolecule bin1 = new BinaryMolecule(BinaryMoleculeBuilder.asBytes(molecule1, false));
        BinaryMolecule bin2 = new BinaryMolecule(BinaryMoleculeBuilder.asBytes(molecule2, false));

        List<List<Integer>> fp1 = IOCBFingerprint.getSimilarityFingerprint(bin1, depth);
        List<List<Integer>> fp2 = IOCBFingerprint.getSimilarityFingerprint(bin2, depth);

        int shared = 0;
        int size = 0;

        /* the radii 0 to depth, as the similarity search compares them */
        for(int d = 0; d <= depth && d < fp1.size() && d < fp2.size(); d++)
        {
            List<Integer> it1 = fp1.get(d);
            List<Integer> it2 = fp2.get(d);

            int size1 = it1.size();
            int size2 = it2.size();

            for(Integer i : it2)
                it1.remove(i);

            size += size1 + size2;
            shared += size1 - it1.size();
        }

        return size > shared ? shared / (float) (size - shared) : 0.0f;
    }


    /* called with the write lock held */
    private void close() throws IOException
    {
        path = null;
        relation = 0;
        threadCount = 0;

        try
        {
            if(searcher != null)
                searcher.getIndexReader().close();
        }
        finally
        {
            searcher = null;

            if(executor != null)
                executor.shutdown();

            executor = null;

            if(watcher != null)
                watcher.interrupt();

            watcher = null;

            try
            {
                if(folder != null)
                    folder.close();
            }
            finally
            {
                folder = null;
            }
        }
    }
}
