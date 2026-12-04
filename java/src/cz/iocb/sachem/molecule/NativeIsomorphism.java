package cz.iocb.sachem.molecule;

import java.nio.ByteBuffer;



public class NativeIsomorphism
{
    @SuppressWarnings("serial")
    public static class QueryCancelException extends RuntimeException
    {
    }

    @SuppressWarnings("serial")
    public static class IterationLimitExceededException extends Exception
    {
    }


    private final ByteBuffer implementation;


    public NativeIsomorphism(byte[] query, boolean[] restH, SearchMode searchMode, ChargeMode chargeMode,
            IsotopeMode isotopeMode, RadicalMode radicalMode, StereoMode stereoMode)
    {
        this(query, restH, null, searchMode, chargeMode, isotopeMode, radicalMode, stereoMode);
    }


    /*
     * A matcher of a query that stands for all its tautomers, when the tautomerism of the query is given: a molecule
     * matches when one of the tautomers is its substructure.
     */
    public NativeIsomorphism(byte[] query, boolean[] restH, byte[] tautomerism, SearchMode searchMode,
            ChargeMode chargeMode, IsotopeMode isotopeMode, RadicalMode radicalMode, StereoMode stereoMode)
    {
        implementation = create(query, restH, tautomerism, null, searchMode.ordinal(), chargeMode.ordinal(),
                isotopeMode.ordinal(), radicalMode.ordinal(), stereoMode.ordinal());
    }


    /*
     * A matcher of a query that is a SMARTS pattern: a molecule matches when the pattern can be mapped to it. The
     * pattern says by itself what it asks of the charges, the isotopes and the stereo of the atoms and the bonds, so
     * the matcher is told only whether to read them from the molecules.
     */
    public NativeIsomorphism(SmartsQuery smarts)
    {
        implementation = create(smarts.getMolecule(), null, null, smarts.getData(), SearchMode.SUBSTRUCTURE.ordinal(),
                (smarts.usesCharges() ? ChargeMode.DEFAULT_AS_ANY : ChargeMode.IGNORE).ordinal(),
                (smarts.usesIsotopes() ? IsotopeMode.DEFAULT_AS_ANY : IsotopeMode.IGNORE).ordinal(),
                RadicalMode.IGNORE.ordinal(),
                (smarts.hasStereo() ? StereoMode.STRICT : StereoMode.IGNORE).ordinal());
    }


    public float match(byte[] query, long limit) throws IterationLimitExceededException
    {
        return match(implementation, query, limit);
    }


    private static native float match(ByteBuffer implementation, byte[] query, long limit)
            throws IterationLimitExceededException;


    /* the patterns of a query that is a SMARTS pattern are given by the last array; no other query has them */
    private static native ByteBuffer create(byte[] query, boolean[] restH, byte[] tautomerism, byte[] smarts,
            int searchMode, int chargeMode, int isotopeMode, int radicalMode, int stereoMode);


    /* whether PostgreSQL is going to end the current query, which a long search in Java checks to end early */
    public static native boolean isQueryCancelled();
}
