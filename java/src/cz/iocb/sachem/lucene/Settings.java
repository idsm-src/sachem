package cz.iocb.sachem.lucene;



class Settings
{
    /* the key of a document: the identifier of a compound, or the address of a row in an index of an access method */
    static final String idFieldName = "id";
    static final String tidFieldName = "tid";

    /* what the indexer says about the molecule of a row, kept in the indexes of an access method */
    static final String messageFieldName = "message";

    static final String substructureFieldName = "mol_sub";
    static final String similarityFieldName = "mol_sim";
    static final int maximumSimilarityDepth = 3;
}
