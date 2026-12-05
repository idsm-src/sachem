package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.lang.ref.WeakReference;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.NoSuchFileException;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicLong;
import org.apache.lucene.index.CorruptIndexException;
import org.apache.lucene.index.IndexFileNames;
import org.apache.lucene.index.SegmentInfos;
import org.apache.lucene.store.ByteArrayDataInput;
import org.apache.lucene.store.ByteBuffersDataOutput;
import org.apache.lucene.store.Directory;
import org.apache.lucene.store.IOContext;
import org.apache.lucene.store.IndexInput;
import org.apache.lucene.store.IndexOutput;
import org.apache.lucene.store.Lock;



/*
 * The Lucene files of an index of the access method, kept in the pages of the relation of the index.
 *
 * The first page of the relation, the meta page, names the list of the files: a run of consecutive pages that has the
 * name, the length and the runs of pages of every file, and the runs of free pages. A change of the index, by one
 * backend at a time, writes its new files into free pages or into pages added to the relation, then writes a new list
 * and the meta page naming it, which is how the files are committed: the pages are written into the files of the
 * relation and into the log of the database (see storage.c), so a crash, a standby, a backup and a recovery to a point
 * in time all see the files of some commit whole, and the files of the commits after it are in no list there.
 *
 * Other backends may still read the files of an earlier commit, which a change removes from the list: the pages of a
 * removed file, and those of the list itself, are marked by the next transaction identifier and are used again only
 * once no transaction older than that runs (see RelationPages.isRemovable): a search runs within the snapshot of its
 * query, which was taken before the list of the files was read. A standby is told when the pages lose their mark, so
 * that it cancels the queries that could still read them before it replays any later use of them. The pages of the
 * files that a change writes and removes again, which nobody else has seen, are used again at once.
 *
 * A directory is opened either to read the files, by a searcher, or to change them, by a writer, and it reads the list
 * of the files when it is opened; a directory for reading takes the list of a later commit by refresh.
 *
 * The pages are read from the files of the relation mapped into memory, by any thread, and written through the thread
 * of the backend (see storage.c).
 */
final class PageDirectory extends Directory
{
    /*
     * The files of the relation mapped into memory, from which any thread reads the pages. The mapping of a file is
     * shared by the threads, which read it by absolute positions only.
     */
    static final class Mapping
    {
        private static final int segmentPages = RelationPages.getSegmentPages();
        private static final int blockSize = RelationPages.getBlockSize();
        private static final int dataOffset = blockSize - PageFile.pageSize;

        private final String path;

        /* the files mapped so far, by their numbers; a file is mapped anew when a page beyond its mapping is read */
        private volatile ByteBuffer[] segments = new ByteBuffer[0];

        /* every mapping made so far, including those that the files have outgrown, which the inputs may still have */
        private final List<WeakReference<ByteBuffer>> mappings = new ArrayList<WeakReference<ByteBuffer>>();
        private boolean closed = false;


        /* the index in the view of a page (view) at which the bytes that the page holds of a file begin */
        static int offset(int block)
        {
            return (block % segmentPages) * blockSize + dataOffset;
        }


        /* the view holding a page: the mapping of its file of the relation */
        ByteBuffer view(int block) throws IOException
        {
            return segment(block / segmentPages, (long) (block % segmentPages + 1) * blockSize);
        }


        private Mapping(String path)
        {
            this.path = path;
        }


        /*
         * Reads consecutive pages into the target from the offset on, pageSize bytes of each, but only as many as fit
         * into the target for the last one.
         */
        private void read(int block, int count, byte[] target, int offset) throws IOException
        {
            for(int i = 0; i < count; i++)
            {
                int number = block + i;
                int position = (number % segmentPages) * blockSize + dataOffset;
                int start = offset + i * PageFile.pageSize;
                int length = Math.min(PageFile.pageSize, target.length - start);

                segment(number / segmentPages, (long) position + length).get(position, target, start, length);
            }
        }


        private ByteBuffer segment(int index, long needed) throws IOException
        {
            ByteBuffer[] current = segments;

            if(index < current.length && current[index] != null && current[index].capacity() >= needed)
                return current[index];

            synchronized(this)
            {
                if(closed)
                    throw new IOException("the files of the relation are closed");

                current = segments;

                if(index < current.length && current[index] != null && current[index].capacity() >= needed)
                    return current[index];

                String name = index == 0 ? path : path + "." + index;

                try(FileChannel channel = FileChannel.open(Paths.get(name), StandardOpenOption.READ))
                {
                    long size = channel.size();

                    if(size < needed)
                        throw new IOException("file " + name + " has " + size + " bytes, fewer than " + needed);

                    ByteBuffer mapped = channel.map(FileChannel.MapMode.READ_ONLY, 0, size);
                    mapped.order(ByteOrder.LITTLE_ENDIAN);
                    ByteBuffer[] grown = Arrays.copyOf(current, Math.max(current.length, index + 1));
                    grown[index] = mapped;
                    segments = grown;

                    mappings.removeIf(reference -> reference.get() == null);
                    mappings.add(new WeakReference<ByteBuffer>(mapped));

                    return mapped;
                }
            }
        }


        /* lets the mappings go; the collector releases them once nothing has them any more (see Retired) */
        private synchronized void close(long relation)
        {
            if(closed)
                return;

            closed = true;
            segments = new ByteBuffer[0];

            synchronized(retired)
            {
                retired.add(new Retired(relation, new ArrayList<WeakReference<ByteBuffer>>(mappings)));
            }

            mappings.clear();
        }
    }


    /*
     * The mappings of the files of a closed directory, which the collector releases once nothing has them. The files of
     * a relation that has been dropped (REINDEX CONCURRENTLY, DROP INDEX) keep their space on the disk while they are
     * mapped, and the collector may find the mappings unreachable much later, so it is asked to release them as soon as
     * the backend opens the files of an index again and finds the relation of mappings that are still there gone.
     */
    private static final class Retired
    {
        private final long relation;
        private final List<WeakReference<ByteBuffer>> mappings;


        private Retired(long relation, List<WeakReference<ByteBuffer>> mappings)
        {
            this.relation = relation;
            this.mappings = mappings;
        }
    }


    private static final List<Retired> retired = new ArrayList<Retired>();


    /*
     * Asks the collector to release the mappings of the files of the relations that have been dropped (see Retired).
     * Called by the thread of the backend.
     */
    static void releaseDropped() throws IOException
    {
        boolean collect = false;

        synchronized(retired)
        {
            Iterator<Retired> iterator = retired.iterator();

            while(iterator.hasNext())
            {
                Retired entry = iterator.next();
                entry.mappings.removeIf(reference -> reference.get() == null);

                if(entry.mappings.isEmpty())
                {
                    iterator.remove();
                }
                else if(!RelationPages.isLive(entry.relation))
                {
                    iterator.remove();
                    collect = true;
                }
            }
        }

        if(collect)
            System.gc();
    }



    /* a run of free pages; the pages of a run marked by a transaction identifier may be read by older transactions */
    private static final class FreeRun
    {
        private int start;
        private int count;
        private long transaction;

        /* the run was marked, but no transaction can read it any more: a standby is told before it is used */
        private boolean released;


        private FreeRun(int start, int count, long transaction)
        {
            this.start = start;
            this.count = count;
            this.transaction = transaction;
        }
    }


    /* a file that is being written: the runs of its pages so far */
    static final class Writing
    {
        final String name;
        final long id;
        final boolean temporary;

        private int[] starts = new int[4];
        private int[] counts = new int[4];
        private int runs = 0;
        private long length = 0;
        private boolean removed = false;


        private Writing(String name, long id, boolean temporary)
        {
            this.name = name;
            this.id = id;
            this.temporary = temporary;
        }


        private void addRun(int start, int count)
        {
            if(runs > 0 && starts[runs - 1] + counts[runs - 1] == start)
            {
                counts[runs - 1] += count;
                return;
            }

            if(runs == starts.length)
            {
                starts = Arrays.copyOf(starts, 2 * runs);
                counts = Arrays.copyOf(counts, 2 * runs);
            }

            starts[runs] = start;
            counts[runs] = count;
            runs++;
        }
    }


    private static final int magic = 0x53444952;
    private static final int format = 1;

    /* the pages that the files may take beyond their size before the segments at the end are written anew (8 MB) */
    private static final long relocationSlack = 1024;

    /* the lock that Lucene asks for: the backend takes care that only one writer changes the files at a time */
    private static final Lock noLock = new Lock()
    {
        @Override
        public void close()
        {
        }


        @Override
        public void ensureValid()
        {
        }
    };

    private final long relation;
    private final boolean writable;
    private final Mapping mapping;

    /* the files by their names: a PageFile, or a Writing while it is written */
    private final ConcurrentHashMap<String, Object> files = new ConcurrentHashMap<String, Object>();

    /* the commit that the directory has, as the meta page names it */
    private long generation;
    private int listBlock;
    private long listLength;
    private int end;
    private long nextId;

    /*
     * What a change needs: the files of the commit that it changes, by their numbers; the runs of free pages, by the
     * order of their pages; the number of the pages of the relation; the files of the commit that it has removed.
     */
    private final Map<Long, PageFile> committed = new HashMap<Long, PageFile>();
    private final List<FreeRun> free = new ArrayList<FreeRun>();
    private int blocks;
    private final List<PageFile> removed = new ArrayList<PageFile>();
    private long reuseHorizon = 0;
    private boolean reuseLogged = false;

    private final AtomicLong temporaryCounter = new AtomicLong();


    private PageDirectory(long relation, boolean writable) throws IOException
    {
        this.relation = relation;
        this.writable = writable;
        this.mapping = new Mapping(BackendThread.call(() -> RelationPages.getPath(relation)));
    }


    /* opens the files of the relation of the given handle for reading */
    static PageDirectory open(long relation) throws IOException
    {
        releaseDropped();

        PageDirectory directory = new PageDirectory(relation, false);
        directory.load(directory.readMeta());

        return directory;
    }


    /*
     * Opens the files of the relation of the given handle for a change, which the backend lets only one writer make
     * at a time. The pages that earlier changes have given back may be used again only when reuse is allowed: the
     * backend forbids it while something reads the files that no snapshot protects.
     */
    static PageDirectory openForChange(long relation, boolean reuse) throws IOException
    {
        releaseDropped();

        PageDirectory directory = new PageDirectory(relation, true);
        directory.load(directory.readMeta());
        directory.prepareChange(reuse);

        return directory;
    }


    long getGeneration()
    {
        return generation;
    }


    private long[] readMeta() throws IOException
    {
        return BackendThread.call(() -> RelationPages.readMeta(relation));
    }


    /*
     * Takes over the files of the commit that the meta page names now, if it is another one than that of the
     * directory. Called with no file being read.
     */
    void refresh() throws IOException
    {
        long[] meta = readMeta();

        if(meta[0] != generation)
            load(meta);
    }


    /*
     * Takes over the commit that the given meta page names. The list is read whole before the directory changes, so
     * that a failed read leaves the directory with the commit it had, which the next refresh reads again.
     */
    private void load(long[] meta) throws IOException
    {
        int newListBlock = (int) meta[1];
        long newListLength = meta[2];
        long newNextId = 1;
        List<PageFile> newFiles = new ArrayList<PageFile>();
        List<FreeRun> newFree = new ArrayList<FreeRun>();

        if(newListBlock != RelationPages.noBlock)
        {
            byte[] list = new byte[(int) newListLength];

            mapping.read(newListBlock, (int) PageFile.pageCount(newListLength), list, 0);

            ByteArrayDataInput input = new ByteArrayDataInput(list);

            if(input.readInt() != magic || input.readInt() != format)
                throw new CorruptIndexException("the list of the files is damaged", "relation " + relation);

            newNextId = input.readVLong();

            for(int count = input.readVInt(); count > 0; count--)
            {
                String name = input.readString();
                long id = input.readVLong();
                long length = input.readVLong();
                int runs = input.readVInt();

                int[] starts = new int[runs];
                int[] counts = new int[runs];

                for(int i = 0; i < runs; i++)
                {
                    starts[i] = input.readVInt();
                    counts[i] = input.readVInt();
                }

                newFiles.add(new PageFile(name, id, length, starts, counts));
            }

            for(int count = input.readVInt(); count > 0; count--)
                newFree.add(new FreeRun(input.readVInt(), input.readVInt(), input.readVLong()));
        }

        generation = meta[0];
        listBlock = newListBlock;
        listLength = newListLength;
        end = (int) meta[3];
        nextId = newNextId;

        files.clear();
        committed.clear();
        free.clear();

        for(PageFile file : newFiles)
        {
            files.put(file.name, file);
            committed.put(file.id, file);
        }

        free.addAll(newFree);
    }


    /*
     * Prepares the pages for a change: the pages beyond those of the commit are free, as they are those of a change
     * that has not ended; the runs given back by the commits of earlier changes are free once no transaction can read
     * them any more.
     */
    private void prepareChange(boolean reuse) throws IOException
    {
        blocks = BackendThread.call(() -> RelationPages.blocks(relation));

        if(blocks > end)
            free.add(new FreeRun(end, blocks - end, 0));

        for(FreeRun run : free)
        {
            if(run.transaction != 0 && reuse && BackendThread.call(() -> RelationPages.isRemovable(run.transaction)))
            {
                reuseHorizon = Math.max(reuseHorizon, run.transaction);
                run.transaction = 0;
                run.released = true;
            }
        }

        free.sort((a, b) -> Integer.compare(a.start, b.start));
    }


    /* gives the pages of a file back; called with the lock of the directory held */
    private void addFree(int[] starts, int[] counts, int runs, long transaction)
    {
        for(int i = 0; i < runs; i++)
            if(counts[i] > 0)
                free.add(new FreeRun(starts[i], counts[i], transaction));
    }


    /*
     * Takes a run of at most the given number of pages for a file (of exactly that number when whole is set): free
     * pages that no transaction can read, the first such run, or else pages added at the end of the relation. Called
     * by the thread of the backend with the lock of the directory held.
     */
    private int[] allocate(int count, boolean whole) throws IOException
    {
        for(int i = 0; i < free.size(); i++)
        {
            FreeRun run = free.get(i);

            if(run.transaction != 0 || run.count == 0 || whole && run.count < count)
                continue;

            if(run.released && !reuseLogged)
            {
                RelationPages.logReuse(relation, reuseHorizon);
                reuseLogged = true;
            }

            int taken = Math.min(count, run.count);
            int[] result = new int[] { run.start, taken };

            run.start += taken;
            run.count -= taken;

            if(run.count == 0)
                free.remove(i);

            return result;
        }

        int[] result = new int[] { blocks, count };
        blocks += count;

        return result;
    }


    /* writes the bytes of a buffer of an output into new pages of its file */
    void writePages(Writing file, byte[] data, int length) throws IOException
    {
        BackendThread.call(() -> {
            int pages = (int) PageFile.pageCount(length);
            int done = 0;

            while(done < pages)
            {
                int[] run;

                synchronized(this)
                {
                    run = allocate(pages - done, false);
                }

                int offset = done * PageFile.pageSize;
                int bytes = (int) Math.min((long) run[1] * PageFile.pageSize, length - offset);

                RelationPages.write(relation, run[0], run[1], data, offset, bytes);

                synchronized(this)
                {
                    file.addRun(run[0], run[1]);
                    file.length += bytes;
                }

                done += run[1];
            }

            return null;
        });
    }


    /* an output of the file has ended: the file has all its pages now */
    synchronized void closeOutput(Writing writing, long length) throws IOException
    {
        PageFile file = new PageFile(writing.name, writing.id, length, Arrays.copyOf(writing.starts, writing.runs),
                Arrays.copyOf(writing.counts, writing.runs));

        if(writing.removed)
            addFree(file.starts, file.counts, file.starts.length, 0);
        else if(!files.replace(writing.name, writing, file))
            throw new IOException("file " + writing.name + " has disappeared while it was written");
    }


    /* an input of the file opened by the directory is closed */
    synchronized void release(PageFile file)
    {
        file.readers--;

        if(file.removed && file.readers == 0)
            addFree(file.starts, file.counts, file.starts.length, 0);
    }


    @Override
    public String[] listAll() throws IOException
    {
        String[] names = files.keySet().toArray(new String[0]);
        Arrays.sort(names);

        return names;
    }


    @Override
    public synchronized void deleteFile(String name) throws IOException
    {
        checkWritable();

        Object entry = files.remove(name);

        if(entry == null)
            throw new NoSuchFileException(name);

        if(entry instanceof Writing)
        {
            ((Writing) entry).removed = true;
            return;
        }

        PageFile file = (PageFile) entry;

        if(committed.get(file.id) != null)
        {
            /* a committed file may have been renamed: its pages are given back once, by the last of its names */
            if(!files.values().stream().anyMatch(e -> e instanceof PageFile && ((PageFile) e).id == file.id))
                removed.add(file);
        }
        else
        {
            file.removed = true;

            if(file.readers == 0)
                addFree(file.starts, file.counts, file.starts.length, 0);
        }
    }


    @Override
    public long fileLength(String name) throws IOException
    {
        Object entry = files.get(name);

        if(entry == null)
            throw new NoSuchFileException(name);

        if(entry instanceof Writing)
        {
            synchronized(this)
            {
                return ((Writing) entry).length;
            }
        }

        return ((PageFile) entry).length;
    }


    private synchronized long newId()
    {
        return nextId++;
    }


    @Override
    public IndexOutput createOutput(String name, IOContext context) throws IOException
    {
        checkWritable();

        Writing writing = new Writing(name, newId(), false);

        if(files.putIfAbsent(name, writing) != null)
            throw new FileAlreadyExistsException(name);

        return new PageOutput(this, writing);
    }


    @Override
    public IndexOutput createTempOutput(String prefix, String suffix, IOContext context) throws IOException
    {
        checkWritable();

        while(true)
        {
            String name = IndexFileNames.segmentFileName(prefix,
                    suffix + "_" + Long.toString(temporaryCounter.getAndIncrement(), Character.MAX_RADIX), "tmp");

            Writing writing = new Writing(name, newId(), true);

            if(files.putIfAbsent(name, writing) == null)
                return new PageOutput(this, writing);
        }
    }


    @Override
    public void sync(Collection<String> names) throws IOException
    {
        /* the pages are logged; the files are committed by publish */
    }


    @Override
    public void syncMetaData() throws IOException
    {
    }


    @Override
    public synchronized void rename(String source, String dest) throws IOException
    {
        checkWritable();

        Object entry = files.get(source);

        if(!(entry instanceof PageFile))
            throw new NoSuchFileException(source);

        if(files.putIfAbsent(dest, ((PageFile) entry).renamed(dest)) != null)
            throw new FileAlreadyExistsException(dest);

        files.remove(source);
    }


    @Override
    public IndexInput openInput(String name, IOContext context) throws IOException
    {
        Object entry = files.get(name);

        if(entry == null)
            throw new NoSuchFileException(name);

        if(!(entry instanceof PageFile))
            throw new IOException("file " + name + " is being written");

        PageFile file = (PageFile) entry;

        synchronized(this)
        {
            file.readers++;
        }

        return new PageInput(this, file, mapping, "PageInput(" + name + ")", 0, file.length, false);
    }


    @Override
    public Lock obtainLock(String name) throws IOException
    {
        return noLock;
    }


    /* lets the mappings of the files go; the readers and the writer of the directory have been closed before */
    @Override
    public void close() throws IOException
    {
        mapping.close(relation);
    }


    @Override
    public Set<String> getPendingDeletions() throws IOException
    {
        return Collections.emptySet();
    }


    private void checkWritable() throws IOException
    {
        if(!writable)
            throw new IOException("the files of the index are open for reading only");
    }


    /*
     * Copies the files of the last commit of another directory into this one, which a new index is built in.
     */
    void copyCommit(Directory source) throws IOException
    {
        SegmentInfos infos = SegmentInfos.readLatestCommit(source);

        for(String name : infos.files(true))
            copyFrom(source, name, name, IOContext.DEFAULT);
    }


    /*
     * Commits the files as they are now: writes the list of the files and the meta page naming it. Called by the
     * thread of the backend once the writer has closed every output; the temporary files are left out.
     */
    void publish() throws IOException
    {
        if(!BackendThread.isBackend())
            throw new IllegalStateException("the files are committed by the thread of the backend");

        long transaction = RelationPages.nextTransaction();

        List<PageFile> list = new ArrayList<PageFile>();

        synchronized(this)
        {
            /*
             * The runs that the change has found read by no transaction any more lose their marks in the list, and any
             * later change uses them as pages that nobody has seen, or leaves them beyond the end of the files: a
             * standby is told now, unless the change has told it before it used them itself.
             */
            if(reuseHorizon != 0 && !reuseLogged)
            {
                RelationPages.logReuse(relation, reuseHorizon);
                reuseLogged = true;
            }

            for(Object entry : files.values())
            {
                if(entry instanceof Writing)
                    throw new IOException("file " + ((Writing) entry).name + " is still being written");

                PageFile file = (PageFile) entry;

                if(isTemporary(file))
                    deleteFile(file.name);
                else
                    list.add(file);
            }

            for(PageFile file : removed)
                addFree(file.starts, file.counts, file.starts.length, transaction);

            removed.clear();

            if(listBlock != RelationPages.noBlock)
                addFree(new int[] { listBlock }, new int[] { (int) PageFile.pageCount(listLength) }, 1, transaction);

            list.sort((a, b) -> a.name.compareTo(b.name));
            mergeFree();

            /* the list is written into consecutive pages, of the size that it has with the runs as they are now */
            int pages = (int) PageFile.pageCount(serialize(list).length + 16);
            int[] run = allocate(pages, true);

            int used = run[0] + run[1];

            for(PageFile file : list)
                for(int i = 0; i < file.starts.length; i++)
                    used = Math.max(used, file.starts[i] + file.counts[i]);

            for(FreeRun free : free)
                if(free.transaction != 0)
                    used = Math.max(used, free.start + free.count);

            /* the free pages at the end are those beyond the end of the commit, which the list does not need */
            final int newEnd = used;

            free.removeIf(f -> f.start >= newEnd);

            for(FreeRun free : free)
                if(free.start + free.count > newEnd)
                    free.count = newEnd - free.start;

            byte[] data = serialize(list);

            if(PageFile.pageCount(data.length) > run[1])
                throw new IOException("the list of the files has outgrown its pages");

            RelationPages.write(relation, run[0], run[1], data, 0, data.length);
            RelationPages.writeMeta(relation, generation + 1, run[0], data.length, newEnd);

            generation++;
            listBlock = run[0];
            listLength = data.length;
            end = newEnd;

            committed.clear();

            for(PageFile file : list)
                committed.put(file.id, file);
        }
    }


    private static boolean isTemporary(PageFile file)
    {
        return file.name.endsWith(".tmp");
    }


    /* joins the adjacent runs of free pages of the same mark; called with the lock of the directory held */
    private void mergeFree()
    {
        free.removeIf(f -> f.count == 0);
        free.sort((a, b) -> Integer.compare(a.start, b.start));

        List<FreeRun> merged = new ArrayList<FreeRun>();

        for(FreeRun run : free)
        {
            FreeRun last = merged.isEmpty() ? null : merged.get(merged.size() - 1);

            if(last != null && last.start + last.count == run.start && last.transaction == run.transaction)
            {
                last.count += run.count;
                last.released |= run.released;
            }
            else
            {
                merged.add(run);
            }
        }

        free.clear();
        free.addAll(merged);
    }


    private byte[] serialize(List<PageFile> list) throws IOException
    {
        ByteBuffersDataOutput output = new ByteBuffersDataOutput();

        output.writeInt(magic);
        output.writeInt(format);
        output.writeVLong(nextId);
        output.writeVInt(list.size());

        for(PageFile file : list)
        {
            output.writeString(file.name);
            output.writeVLong(file.id);
            output.writeVLong(file.length);
            output.writeVInt(file.starts.length);

            for(int i = 0; i < file.starts.length; i++)
            {
                output.writeVInt(file.starts[i]);
                output.writeVInt(file.counts[i]);
            }
        }

        int count = 0;

        for(FreeRun run : free)
            if(run.count > 0)
                count++;

        output.writeVInt(count);

        for(FreeRun run : free)
        {
            if(run.count > 0)
            {
                output.writeVInt(run.start);
                output.writeVInt(run.count);
                output.writeVLong(run.transaction);
            }
        }

        return output.toArrayCopy();
    }


    /*
     * The segments to write anew so that the relation can shrink: when the end of the files lies more than a quarter
     * beyond what the files take, the segments that have pages beyond about what they take are written anew into the
     * free pages nearer to the start of the relation, which a change takes first, as many of them as these pages take
     * that no transaction can read. Their pages are given back then, and the commit after the next one cuts the end of
     * the relation off (see PageDirectory.publish and truncate_free_end of index.c). Returns no segment when the
     * relation is small enough or when the pages to write them into are not free yet.
     */
    synchronized Set<String> selectRelocated()
    {
        long live = PageFile.pageCount(listLength);
        Map<String, Long> highest = new HashMap<String, Long>();
        Map<String, Long> sizes = new HashMap<String, Long>();

        for(Object entry : files.values())
        {
            if(!(entry instanceof PageFile))
                continue;

            PageFile file = (PageFile) entry;
            live += file.pages();

            if(!file.name.startsWith("_"))
                continue;

            String segment = IndexFileNames.parseSegmentName(file.name);
            long high = 0;

            for(int i = 0; i < file.starts.length; i++)
                high = Math.max(high, file.starts[i] + file.counts[i]);

            highest.merge(segment, high, Math::max);
            sizes.merge(segment, file.pages(), Long::sum);
        }

        if(end <= live + live / 4 + relocationSlack)
            return Collections.emptySet();

        long cutoff = live + live / 10 + relocationSlack;
        long room = 0;

        for(FreeRun run : free)
            if(run.transaction == 0 && run.start < cutoff)
                room += Math.min(run.start + run.count, cutoff) - run.start;

        /*
         * The segments are taken from the one that reaches the farthest, as long as they fit into the free pages before
         * the cutoff with some room to spare: moving a segment from below one that stays would not let the end move.
         */
        List<Map.Entry<String, Long>> segments = new ArrayList<Map.Entry<String, Long>>(highest.entrySet());
        segments.sort((a, b) -> Long.compare(b.getValue(), a.getValue()));

        Set<String> result = new HashSet<String>();
        long moved = 0;

        for(Map.Entry<String, Long> segment : segments)
        {
            long size = sizes.get(segment.getKey());

            if(segment.getValue() <= cutoff || moved + size + (moved + size) / 10 > room)
                break;

            result.add(segment.getKey());
            moved += size;
        }

        return result;
    }


    /* tells whether some pages that earlier commits have given back are still marked, as a transaction may read them */
    synchronized boolean hasMarked()
    {
        for(FreeRun run : free)
            if(run.transaction != 0)
                return true;

        return false;
    }


    /*
     * Tells whether a commit of the files as they are would move their end nearer to the start of the relation: when
     * the pages that the change has found no transaction to read any more lie at the end.
     */
    synchronized boolean canLowerEnd()
    {
        long used = listBlock == RelationPages.noBlock ? 1 : listBlock + PageFile.pageCount(listLength);

        for(Object entry : files.values())
            if(entry instanceof PageFile)
                for(int i = 0; i < ((PageFile) entry).starts.length; i++)
                    used = Math.max(used, ((PageFile) entry).starts[i] + ((PageFile) entry).counts[i]);

        for(FreeRun run : free)
            if(run.transaction != 0)
                used = Math.max(used, run.start + run.count);

        return used < end;
    }


    /* the sizes of the files and the pages of the relation, for the information about an index */
    synchronized long[] getSizes()
    {
        long size = 0;
        long pages = 0;

        for(Object entry : files.values())
        {
            if(entry instanceof PageFile)
            {
                size += ((PageFile) entry).length;
                pages += ((PageFile) entry).pages();
            }
        }

        long freePages = 0;

        for(FreeRun run : free)
            freePages += run.count;

        return new long[] { size, pages, freePages, end };
    }
}
