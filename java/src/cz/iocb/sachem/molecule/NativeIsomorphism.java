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
        implementation = create(query, restH, tautomerism, searchMode.ordinal(), chargeMode.ordinal(),
                isotopeMode.ordinal(), radicalMode.ordinal(), stereoMode.ordinal());
    }


    public float match(byte[] query, long limit) throws IterationLimitExceededException
    {
        return match(implementation, query, limit);
    }


    private static native float match(ByteBuffer implementation, byte[] query, long limit)
            throws IterationLimitExceededException;


    private static native ByteBuffer create(byte[] query, boolean[] restH, byte[] tautomerism, int searchMode,
            int chargeMode, int isotopeMode, int radicalMode, int stereoMode);


    /* whether PostgreSQL is going to end the current query, which a long search in Java checks to end early */
    public static native boolean isQueryCancelled();
}
