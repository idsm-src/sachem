#ifndef INDEXER_H_
#define INDEXER_H_

#include <postgres.h>
#include "java.h"


/* the identifier of a row that has none, and of every compound of an index of the configuration (its key is one) */
#define INDEXER_NO_ID   PG_INT64_MIN


/* a molecule whose document could not be created, with what the indexer says about it */
typedef struct
{
    int64 key;
    char *message;
}
IndexerError;


/*
 * The indexer of the Java side, which writes the documents of the molecules into the files of an index: of an index of
 * the configuration for sync_data, and of an index of the access method.
 */
jobject indexer_init(void);
void indexer_terminate(jobject indexer);
void indexer_begin(jobject indexer, const char *path, int segments, int bufferedDocs, double bufferSize, bool tids);
void indexer_begin_changes(jobject indexer, const char *path, int segments, int bufferedDocs, double bufferSize);
VarChar *indexer_add(jobject indexer, int64 key, int64 id, const char *molfile, size_t length);
void indexer_delete(jobject indexer, int64 key);
void indexer_delete_keys(jobject indexer, const int64 *keys, int count);
bool indexer_get_marks(jobject indexer, int64 *generation, int64 *token);
void indexer_set_marks(jobject indexer, int64 generation, int64 token);
void indexer_commit(jobject indexer, bool optimize);
void indexer_commit_changes(jobject indexer);
void indexer_rollback(jobject indexer);
int indexer_error_count(jobject indexer);
IndexerError *indexer_get_errors(jobject indexer, int *count);

/*
 * The reader of the keys of all documents of an index of the access method.
 */
jobject key_reader_open(const char *path);
int key_reader_next(jobject reader, int64 *keys, int limit);
void key_reader_close(jobject reader, bool failed);

#endif /* INDEXER_H_ */
