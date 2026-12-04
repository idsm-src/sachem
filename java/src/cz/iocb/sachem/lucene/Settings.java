package cz.iocb.sachem.lucene;



class Settings
{
    /* the key of a document: the identifier of a compound, or the address of a row in an index of an access method */
    static final String idFieldName = "id";
    static final String tidFieldName = "tid";

    /*
     * What the indexer says about the molecule of a row, kept in the indexes of an access method, with the kind of the
     * message, which is searched for: a warning about an indexed molecule, or an error of a molecule that is left out.
     */
    static final String messageFieldName = "message";
    static final String messageKindFieldName = "message_kind";
    static final String warningKind = "warning";
    static final String errorKind = "error";

    /* the keys of the marks that the commits of an index of an access method bear */
    static final String generationKey = "generation";
    static final String tokenKey = "token";

    static final String substructureFieldName = "mol_sub";

    /*
     * The kinds of the atoms of a molecule, which the documents of the molecules indexed since the version 3.2 have;
     * a search uses them in the segments in which every molecule has them.
     */
    static final String atomKindFieldName = "mol_atom";
    static final String similarityFieldName = "mol_sim";
    static final int maximumSimilarityDepth = 3;
}
