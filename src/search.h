#ifndef SEARCH_H_
#define SEARCH_H_

#include <postgres.h>
#include "java.h"


/*
 * The searcher of the Java side, which the search functions use for the indexes of the configuration and the scans of
 * the access method for its indexes.
 */
void lucene_search_init(void);
jobject lucene_open(const char *indexName, const char *path, int32 threads, bool tids, int64 generation);
void lucene_free(jobject lucene);

jobject lucene_subsearch(jobject lucene, VarChar *query, int32 topn, bool sort, Oid search, Oid charge, Oid isotope,
        Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit);
jobject lucene_simsearch(jobject lucene, VarChar *query, int32 topn, bool sort, float4 threshold, int32 radius,
        Oid aromaticity, Oid tautomers);
void check_similarity_arguments(float4 threshold, int32 radius);

jobject lucene_submatch(const char *molecule, size_t length, VarChar *query, Oid search, Oid charge, Oid isotope,
        Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit);
jobject lucene_simmatch(const char *molecule, size_t length, VarChar *query, float4 threshold, int32 radius,
        Oid aromaticity, Oid tautomers);
bool lucene_result_matched(jobject handler);

int64 *lucene_result_keys(jobject handler, const char *indexName, uint64 *count);

#endif /* SEARCH_H_ */
