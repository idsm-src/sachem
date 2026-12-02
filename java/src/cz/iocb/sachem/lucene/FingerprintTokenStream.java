package cz.iocb.sachem.lucene;

import org.apache.lucene.analysis.TokenStream;
import org.apache.lucene.analysis.tokenattributes.BytesTermAttribute;
import org.apache.lucene.util.BytesRef;



/*
 * The bits of a fingerprint as the terms of a field of a document. A molecule has about a thousand of them, so a term
 * is given as its bytes, written into one buffer for all the terms, and no text is made of a bit.
 */
public class FingerprintTokenStream extends TokenStream
{
    private final BytesTermAttribute attribute = addAttribute(BytesTermAttribute.class);
    private final BytesRef term = new BytesRef(new byte[FingerprintBitMapping.length]);
    private final int[] bits;
    private int position = 0;


    public FingerprintTokenStream(int[] bits)
    {
        this.bits = bits;
    }


    @Override
    public void reset()
    {
        position = 0;
    }


    @Override
    public boolean incrementToken()
    {
        if(position == bits.length)
            return false;

        FingerprintBitMapping.write(bits[position++], term.bytes);
        attribute.setBytesRef(term);

        return true;
    }
}
