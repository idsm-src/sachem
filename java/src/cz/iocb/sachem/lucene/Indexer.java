package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.nio.file.Paths;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.concurrent.ArrayBlockingQueue;
import java.util.concurrent.ConcurrentLinkedQueue;
import org.apache.lucene.document.BinaryDocValuesField;
import org.apache.lucene.document.Document;
import org.apache.lucene.document.Field;
import org.apache.lucene.document.FieldType;
import org.apache.lucene.document.IntPoint;
import org.apache.lucene.document.NumericDocValuesField;
import org.apache.lucene.index.DirectoryReader;
import org.apache.lucene.index.FieldInfo;
import org.apache.lucene.index.FieldInfos;
import org.apache.lucene.index.IndexOptions;
import org.apache.lucene.index.IndexWriter;
import org.apache.lucene.index.IndexWriterConfig;
import org.apache.lucene.index.SerialMergeScheduler;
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
        private int id;
        private byte[] molecule;

        private IndexItem(int id, byte[] molecule)
        {
            this.id = id;
            this.molecule = molecule;
        }
    }


    public static class IndexError
    {
        public final int id;
        public final String message;

        private IndexError(int id, String message)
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


    private FSDirectory folder;
    private IndexWriter indexer;
    private int segments;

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


    public void begin(String path, int maxSegments, int bufferedDocs, double bufferSize) throws IOException
    {
        folder = FSDirectory.open(Paths.get(path));

        if(bufferedDocs <= 0)
            bufferedDocs = IndexWriterConfig.DISABLE_AUTO_FLUSH;

        if(bufferSize <= 0)
            bufferSize = IndexWriterConfig.DISABLE_AUTO_FLUSH;

        try
        {
            selectFingerprintTypes();

            BalancedMergePolicy policy = new BalancedMergePolicy();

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
                                    document = createDocument(item.id, item.molecule);
                                }
                                catch(Exception e)
                                {
                                    errors.add(new IndexError(item.id, e.toString()));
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


    public String add(int id, byte[] molfile) throws IOException, InterruptedException
    {
        if(exception != null)
            throw new IOException(exception);

        try
        {
            try
            {
                IAtomContainer container = MoleculeCreator.translateMolecule(new String(molfile), true);
                moleculeQueue.put(new IndexItem(id, BinaryMoleculeBuilder.asBytes(container, true)));
            }
            catch(InChIException e)
            {
                IAtomContainer container = MoleculeCreator.translateMolecule(new String(molfile), false);
                moleculeQueue.put(new IndexItem(id, BinaryMoleculeBuilder.asBytes(container, true)));

                return "warning: stereo cannot be determined: " + e.getMessage();
            }
        }
        catch(Exception e)
        {
            return e.getMessage();
        }

        return null;
    }


    public IndexError[] getErrors()
    {
        return errors.toArray(new IndexError[0]);
    }


    public void delete(int id) throws IOException
    {
        indexer.deleteDocuments(IntPoint.newExactQuery(Settings.idFieldName, id));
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
                    moleculeQueue.put(new IndexItem(Integer.MIN_VALUE, null));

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


    private Document createDocument(int id, byte[] binary)
    {
        Document document = new Document();
        document.add(new IntPoint(Settings.idFieldName, id));
        document.add(new NumericDocValuesField(Settings.idFieldName, id));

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
