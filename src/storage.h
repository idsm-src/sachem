#ifndef STORAGE_H_
#define STORAGE_H_

#include <postgres.h>
#include <jni.h>
#include <storage/block.h>
#include <utils/rel.h>


#define META_BLOCK                  0
#define META_MAGIC                  0x53414348
#define META_VERSION                3

/*
 * The page whose lock decides whether a change of the files may use again the pages that earlier changes have given
 * back: a change takes it exclusively when it can, and a reader that no snapshot protects, like the reading of the keys
 * by a vacuum, holds it shared while it reads.
 */
#define REUSE_LOCK_BLOCK            1


/*
 * The meta page of an index of the access method, the first page of its relation. The other pages hold the Lucene
 * files of the index (see PageDirectory of the Java side): the meta page names the run of pages holding the list of
 * the files of the last commit, and every commit raises the generation, which tells the backends that have the files
 * open to take the changes over.
 */
typedef struct
{
    uint32 magic;
    uint32 version;
    uint64 generation;
    BlockNumber list;           /* the first page of the list of the files, InvalidBlockNumber before the first commit */
    BlockNumber end;            /* the pages from this one on are unused */
    uint64 listLength;          /* the length of the list in bytes */
}
SachemMetaPage;


void storage_init(JNIEnv *env);
void storage_prepare_read(Relation index, uint64 generation);
void storage_prepare_change(Relation index);
jlong storage_open(Relation index, bool change);
void storage_end_change(Relation index);
void storage_refuse(bool refuse);
void storage_check_failure(void);
bool storage_failed(void);

#endif /* STORAGE_H_ */
