package cz.iocb.sachem.lucene;



public final class FingerprintBitMapping
{
    private static final char[] b64str = { 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'J', 'K', 'L', 'M', 'N', 'O',
            'P', 'Q', 'R', 'S', 'T', 'U', 'V', 'W', 'X', 'Y', 'Z', 'a', 'b', 'c', 'd', 'e', 'f', 'g', 'h', 'i', 'j',
            'k', 'l', 'm', 'n', 'o', 'p', 'q', 'r', 's', 't', 'u', 'v', 'w', 'x', 'y', 'z', '0', '1', '2', '3', '4',
            '5', '6', '7', '8', '9', '+', '/' };

    /* the number of the characters of a bit, which are as many bytes in a term of an index */
    static final int length = 6;

    private final char[] buffer = new char[length];


    public final String bitAsString(int bit)
    {
        for(int i = 0; i < length; i++)
            buffer[i] = b64str[bit >>> 6 * i & 0x3f];

        return new String(buffer);
    }


    /* reads a bit from the bytes that its text has as a term of an index */
    static final int read(byte[] bytes, int offset)
    {
        int bit = 0;

        for(int i = 0; i < length; i++)
        {
            int c = bytes[offset + i];
            int value = c >= 'A' && c <= 'Z' ? c - 'A' : c >= 'a' && c <= 'z' ? c - 'a' + 26
                    : c >= '0' && c <= '9' ? c - '0' + 52 : c == '+' ? 62 : 63;

            bit |= value << 6 * i;
        }

        return bit;
    }


    /*
     * A number of a bit by which the bits are ordered as their terms are in an index, which orders the terms by
     * their bytes: the characters of a term from its first one, each as its place among the characters.
     */
    static final long getKey(int bit)
    {
        long key = 0;

        for(int i = 0; i < length; i++)
        {
            int value = bit >>> 6 * i & 0x3f;

            key = key << 6 | (value < 52 ? value + 12 : value < 62 ? value - 50 : value - 62);
        }

        return key;
    }


    /* writes the bytes of the term of the bit that has the given key */
    static final void writeKey(long key, byte[] bytes)
    {
        for(int i = 0; i < length; i++)
        {
            int place = (int) (key >>> 6 * (length - 1 - i)) & 0x3f;

            bytes[i] = (byte) b64str[place == 0 ? 62 : place == 1 ? 63 : place < 12 ? place + 50 : place - 12];
        }
    }


    /* writes the bytes that the text of a bit has as a term of an index */
    static final void write(int bit, byte[] bytes)
    {
        for(int i = 0; i < length; i++)
            bytes[i] = (byte) b64str[bit >>> 6 * i & 0x3f];
    }
}
