#ifndef SEARCH_H_
#define SEARCH_H_

#include <postgres.h>
#include <fmgr.h>
#include <access/tupdesc.h>
#include <utils/tuplestore.h>
#include "java.h"


/* a row found in an index of the access method: its identifier, its address and the score of the match */
typedef struct
{
    int64 id;
    int64 tid;
    float4 score;
}
SearchRow;


/* what the indexer has said about the molecule of a row of an index of the access method */
typedef struct
{
    int64 tid;
    char *message;
}
IndexMessage;


/*
 * The searcher of the Java side, which the search functions use for the indexes of the configuration and the scans of
 * the access method for its indexes.
 */
void lucene_search_init(void);
jobject lucene_open(const char *indexName, const char *path, int32 threads, bool tids, int64 generation);
void lucene_free(jobject lucene);

int32 lucene_index_size(jobject lucene);
bool lucene_commit_marks(jobject lucene, int64 *generation, int64 *token);

jobject lucene_subsearch(jobject lucene, VarChar *query, int32 topn, bool sort, Oid search, Oid charge, Oid isotope,
        Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit, bool rows);
jobject lucene_simsearch(jobject lucene, VarChar *query, int32 topn, bool sort, float4 threshold, int32 radius,
        Oid aromaticity, Oid tautomers, bool rows);
void check_similarity_arguments(float4 threshold, int32 radius);

jobject lucene_submatch(const char *molecule, size_t length, VarChar *query, Oid search, Oid charge, Oid isotope,
        Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit);
jobject lucene_simmatch(const char *molecule, size_t length, VarChar *query, float4 threshold, int32 radius,
        Oid aromaticity, Oid tautomers);
bool lucene_result_matched(jobject handler);

double lucene_subestimate(jobject lucene, VarChar *query, Oid search, Oid charge, Oid isotope, Oid radical, Oid stereo,
        Oid aromaticity, Oid tautomers, int64 matchingLimit);

int64 *lucene_result_keys(jobject handler, const char *indexName, uint64 *count);
SearchRow *lucene_result_rows(jobject handler, uint64 *count);
IndexMessage *lucene_messages(jobject lucene, uint64 *count);

Tuplestorestate *init_result_store(FunctionCallInfo fcinfo, TupleDesc *desc);

#endif /* SEARCH_H_ */
