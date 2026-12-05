package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.util.zip.CRC32;
import org.apache.lucene.store.IndexOutput;



/*
 * Writes a new file into the pages of a relation. The bytes are collected in a buffer of whole pages, which is written
 * when it is full, into pages that the directory gives the file then.
 */
final class PageOutput extends IndexOutput
{
    /* the pages written at a time */
    static final int bufferPages = Math.max(Integer.getInteger("sachem.writePages", 32), 1);

    private final PageDirectory directory;
    private final PageDirectory.Writing file;
    private final byte[] buffer = new byte[bufferPages * PageFile.pageSize];
    private int position = 0;
    private long written = 0;

    /* the checksum of the bytes written, which has those of the buffer up to the index checked */
    private final CRC32 checksum = new CRC32();
    private int checked = 0;

    private boolean closed = false;


    PageOutput(PageDirectory directory, PageDirectory.Writing file)
    {
        super("PageOutput(" + file.name + ")", file.name);

        this.directory = directory;
        this.file = file;
    }


    private void flush() throws IOException
    {
        checksum.update(buffer, checked, position - checked);

        directory.writePages(file, buffer, position);

        written += position;
        position = 0;
        checked = 0;
    }


    @Override
    public void writeByte(byte b) throws IOException
    {
        if(position == buffer.length)
            flush();

        buffer[position++] = b;
    }


    @Override
    public void writeBytes(byte[] b, int offset, int length) throws IOException
    {
        while(length > 0)
        {
            if(position == buffer.length)
                flush();

            int count = Math.min(length, buffer.length - position);
            System.arraycopy(b, offset, buffer, position, count);

            position += count;
            offset += count;
            length -= count;
        }
    }


    @Override
    public long getFilePointer()
    {
        return written + position;
    }


    @Override
    public long getChecksum() throws IOException
    {
        checksum.update(buffer, checked, position - checked);
        checked = position;

        return checksum.getValue();
    }


    @Override
    public void close() throws IOException
    {
        if(closed)
            return;

        closed = true;

        if(position > 0)
            flush();

        directory.closeOutput(file, written);
    }
}
