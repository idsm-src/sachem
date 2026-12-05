package cz.iocb.sachem.lucene;

import java.io.EOFException;
import java.io.IOException;
import java.nio.ByteBuffer;
import org.apache.lucene.store.IndexInput;
import org.apache.lucene.store.RandomAccessInput;



/*
 * Reads a file kept in the pages of a relation, or a slice of it, from the files of the relation mapped into memory:
 * the bytes are read from a window, a page of the file of the relation, which the mapping of that file shows. Nothing
 * is copied, and the mappings are shared by all inputs and threads, which read them by absolute positions only.
 */
final class PageInput extends IndexInput implements RandomAccessInput
{
    private final PageDirectory directory;
    private final PageFile file;
    private final PageDirectory.Mapping mapping;

    /* the part of the file that the input reads */
    private final long sliceStart;
    private final long sliceEnd;

    /* a clone or a slice, which is not closed */
    private boolean derived;
    private boolean closed = false;

    /*
     * The window: the bytes of the file from the position windowStart on are those of the view from the index
     * windowBase on, up to the index limit, which the window does not pass beyond the slice; the next byte is read from
     * the index position.
     */
    private ByteBuffer view = null;
    private long windowStart;
    private int windowBase = 0;
    private int position = 0;
    private int limit = 0;


    PageInput(PageDirectory directory, PageFile file, PageDirectory.Mapping mapping, String description,
            long sliceStart, long sliceLength, boolean derived)
    {
        super(description);

        this.directory = directory;
        this.file = file;
        this.mapping = mapping;
        this.sliceStart = sliceStart;
        this.sliceEnd = sliceStart + sliceLength;
        this.derived = derived;
        this.windowStart = sliceStart;
    }


    /* the position in the file of the next byte to read */
    private long pointer()
    {
        return windowStart + position - windowBase;
    }


    /* makes the window the page that holds the given position of the file; the position becomes the next one to read */
    private void refill(long absolute) throws IOException
    {
        if(absolute >= sliceEnd || absolute < sliceStart)
            throw new EOFException("read past EOF: " + this);

        long page = absolute / PageFile.pageSize;
        int run = file.runOf(page);
        int block = file.starts[run] + (int) (page - file.firsts[run]);

        view = mapping.view(block);
        windowStart = page * PageFile.pageSize;
        windowBase = PageDirectory.Mapping.offset(block);
        limit = windowBase + (int) Math.min(PageFile.pageSize, sliceEnd - windowStart);
        position = windowBase + (int) (absolute - windowStart);
    }


    @Override
    public byte readByte() throws IOException
    {
        if(position >= limit)
            refill(pointer());

        return view.get(position++);
    }


    @Override
    public void readBytes(byte[] b, int offset, int len) throws IOException
    {
        while(len > 0)
        {
            if(position >= limit)
                refill(pointer());

            int count = Math.min(len, limit - position);
            view.get(position, b, offset, count);

            position += count;
            offset += count;
            len -= count;
        }
    }


    @Override
    public short readShort() throws IOException
    {
        if(limit - position >= Short.BYTES)
        {
            short value = view.getShort(position);
            position += Short.BYTES;
            return value;
        }

        return super.readShort();
    }


    @Override
    public int readInt() throws IOException
    {
        if(limit - position >= Integer.BYTES)
        {
            int value = view.getInt(position);
            position += Integer.BYTES;
            return value;
        }

        return super.readInt();
    }


    @Override
    public long readLong() throws IOException
    {
        if(limit - position >= Long.BYTES)
        {
            long value = view.getLong(position);
            position += Long.BYTES;
            return value;
        }

        return super.readLong();
    }


    @Override
    public void readLongs(long[] dst, int offset, int length) throws IOException
    {
        for(int i = 0; i < length; i++)
            dst[offset + i] = readLong();
    }


    @Override
    public void readInts(int[] dst, int offset, int length) throws IOException
    {
        for(int i = 0; i < length; i++)
            dst[offset + i] = readInt();
    }


    @Override
    public void readFloats(float[] dst, int offset, int length) throws IOException
    {
        for(int i = 0; i < length; i++)
            dst[offset + i] = Float.intBitsToFloat(readInt());
    }


    @Override
    public long getFilePointer()
    {
        return pointer() - sliceStart;
    }


    @Override
    public void seek(long pos) throws IOException
    {
        if(pos < 0 || pos > sliceEnd - sliceStart)
            throw new EOFException("seek past EOF: " + pos + " of " + this);

        long absolute = sliceStart + pos;
        long relative = absolute - windowStart;

        if(view != null && relative >= 0 && windowBase + relative <= limit)
        {
            position = windowBase + (int) relative;
        }
        else
        {
            windowStart = absolute;
            windowBase = 0;
            position = 0;
            limit = 0;
        }
    }


    @Override
    public long length()
    {
        return sliceEnd - sliceStart;
    }


    /*
     * The index in the view of the bytes of the slice from the given position on, read into the window if needed, or
     * -1 when they lie on two pages, which a window does not hold together.
     */
    private int locate(long pos, int width) throws IOException
    {
        long absolute = sliceStart + pos;
        long relative = absolute - windowStart;

        if(view != null && relative >= 0 && windowBase + relative + width <= limit)
            return windowBase + (int) relative;

        if(pos < 0 || absolute + width > sliceEnd)
            throw new EOFException("read past EOF: " + pos + " of " + this);

        refill(absolute);

        return position + width <= limit ? position : -1;
    }


    /* reads the bytes of a value that lies on two pages, the least significant first */
    private long readSplit(long pos, int width) throws IOException
    {
        long value = 0;

        for(int i = 0; i < width; i++)
            value |= (readByte(pos + i) & 0xFFL) << (8 * i);

        return value;
    }


    @Override
    public byte readByte(long pos) throws IOException
    {
        /* the view is taken only after locate, which may change it */
        int index = locate(pos, Byte.BYTES);
        return view.get(index);
    }


    @Override
    public short readShort(long pos) throws IOException
    {
        int index = locate(pos, Short.BYTES);
        return index >= 0 ? view.getShort(index) : (short) readSplit(pos, Short.BYTES);
    }


    @Override
    public int readInt(long pos) throws IOException
    {
        int index = locate(pos, Integer.BYTES);
        return index >= 0 ? view.getInt(index) : (int) readSplit(pos, Integer.BYTES);
    }


    @Override
    public long readLong(long pos) throws IOException
    {
        int index = locate(pos, Long.BYTES);
        return index >= 0 ? view.getLong(index) : readSplit(pos, Long.BYTES);
    }


    @Override
    public void readBytes(long pos, byte[] bytes, int offset, int length) throws IOException
    {
        if(pos < 0 || sliceStart + pos + length > sliceEnd)
            throw new EOFException("read past EOF: " + pos + " of " + this);

        while(length > 0)
        {
            int index = locate(pos, 1);
            int count = Math.min(length, limit - index);
            view.get(index, bytes, offset, count);

            pos += count;
            offset += count;
            length -= count;
        }
    }


    /* a clone shares the window, as a mapping is read by absolute positions only */
    @Override
    public PageInput clone()
    {
        PageInput clone = (PageInput) super.clone();
        clone.derived = true;

        return clone;
    }


    @Override
    public IndexInput slice(String sliceDescription, long offset, long length) throws IOException
    {
        if(offset < 0 || length < 0 || offset + length > sliceEnd - sliceStart)
            throw new IllegalArgumentException("slice() " + sliceDescription + " out of bounds: " + this);

        String description = sliceDescription == null ? toString() : toString() + " [slice=" + sliceDescription + "]";

        return new PageInput(directory, file, mapping, description, sliceStart + offset, length, true);
    }


    @Override
    public void close() throws IOException
    {
        if(derived || closed)
            return;

        closed = true;
        directory.release(file);
    }
}
