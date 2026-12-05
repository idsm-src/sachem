#ifndef INDEX_H_
#define INDEX_H_

#include <postgres.h>
#include <access/tupdesc.h>
#include <utils/tuplestore.h>
#include "java.h"


/*
 * Registers what the access method needs before any of its indexes is opened: the options of the indexes and the
 * handling of the ends of transactions.
 */
void sachem_index_init(void);

/*
 * The functions of the extension that take the name of an index take the name of an index of the access method as
 * well, as it can be written in a query (with a schema or found by the search_path), when the configuration has no
 * index of that name. The functions below serve them: each returns false or NULL when the name is none of an index of
 * the access method, and fails when the caller may not read the table of the index.
 */
bool sachem_index_subsearch(VarChar *name, Tuplestorestate *store, TupleDesc desc, VarChar *query, int32 topn, bool sort,
        Oid search, Oid charge, Oid isotope, Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit);
bool sachem_index_simsearch(VarChar *name, Tuplestorestate *store, TupleDesc desc, VarChar *query, int32 topn, bool sort,
        float4 threshold, int32 radius, Oid aromaticity, Oid tautomers);
jobject sachem_index_searcher(VarChar *name);
bool sachem_index_handle(VarChar *name, jlong *relation);

#endif /* INDEX_H_ */
