/*
 * The pages of the relations of the indexes of the access method as the Java side reads and writes them: the native
 * methods of the class RelationPages, by which the class PageDirectory keeps the Lucene files of an index in the pages
 * of its relation.
 *
 * The Java side reads the pages from the files of the relation, which it maps into its memory, by any of its threads,
 * and the pages are written into the files directly, bypassing the buffers of the database, and logged as the pages of
 * a bulk write of the database are (bulk_write.c): a page that is read is a page of a commit of the files, which
 * nothing writes, whereas the pages being written are free ones, which nothing reads. Only the meta page, which names
 * the files of the last commit, is read and written through the buffers. Pages of the files that the database itself
 * has put into its buffers, by the replay of the log on a standby or after a crash, are written out to the files before
 * a reader reads them (storage_prepare_read, storage_read_meta) and before a change writes the files
 * (storage_prepare_change).
 *
 * The methods are called by the thread of the backend only, while it serves the requests of the threads of Lucene (see
 * BackendThread of the Java side), and only for a relation that the backend has opened for the current transaction
 * (storage_open): the Java side names a relation by a handle, from which the methods take the relation as it is
 * stored, so that a handle kept by the Java side reads and writes nothing once the transaction that has opened the
 * relation has ended. Writing takes a relation that the backend has opened for a change.
 *
 * A failure of the database inside a method cannot be thrown through the frames of the JVM. It is caught, kept, and
 * reported to the Java side as an IOException, and every later call fails at once, until the call from the backend
 * into the JVM has ended: the backend then reports the failure itself (storage_check_failure, which the checks of the
 * calls into the JVM call), and the transaction is rolled back, which frees what the failed method has held. Requests
 * to cancel the query are held off meanwhile; the Java side asks for them by isQueryCancelled.
 */
#include <postgres.h>
#include <access/nbtxlog.h>
#include <access/transam.h>
#include <access/xact.h>
#include <access/xlog.h>
#include <access/xloginsert.h>
#include <catalog/pg_control.h>
#include <common/relpath.h>
#include <miscadmin.h>
#include <storage/bufmgr.h>
#include <storage/bufpage.h>
#include <storage/proc.h>
#include <storage/smgr.h>
#include <utils/memutils.h>
#include <utils/rel.h>
#include <utils/relfilenumbermap.h>
#include <utils/snapmgr.h>
#include "enviroment.h"
#include "java.h"
#include "storage.h"


/* the bytes of a file that a page holds: all that follows its header */
#define PAGE_DATA_OFFSET            MAXALIGN(SizeOfPageHeaderData)
#define PAGE_DATA_SIZE              (BLCKSZ - PAGE_DATA_OFFSET)

/* so many pages are written by one record of the log at most */
#define WRITTEN_PAGES               XLR_MAX_BLOCK_ID

/* PostgreSQL 19 has renamed the function that sets the checksum of a page in place */
#if PG_VERSION_NUM >= 190000
#define PageSetChecksumInplace(page, block) PageSetChecksum(page, block)
#endif

/* so many relations may be open at a time; a transaction rarely opens more than a few */
#define MAX_RELATIONS               256

/* the relations whose buffers a backend remembers to have written out for its readers */
#define FLUSHED_RELATIONS           64


typedef struct
{
    RelFileLocator locator;
    bool logged;                /* the changes of the relation are written into the log */
    bool change;                /* the relation is open for a change */
    bool written;               /* the change has written pages into the files */
    XLogRecPtr redo;            /* the start of the last checkpoint when the change wrote its first page */
}
StorageRelation;


/* a relation whose buffers the backend has written out before it read the files of the generation */
typedef struct
{
    RelFileLocator locator;
    uint64 generation;
    bool recovery;              /* the buffers were written out during recovery, which may have replayed pages since */
}
FlushedRelation;


static StorageRelation relations[MAX_RELATIONS];
static int relationCount = 0;

static FlushedRelation flushed[FLUSHED_RELATIONS];
static int flushedCount = 0;
static int flushedNext = 0;

static bool initialized = false;
static bool registered = false;
static jclass ioExceptionClass = NULL;

/* the failure that a method has met, which the backend reports once the call into the JVM ends */
static MemoryContext failureContext = NULL;
static ErrorData *failure = NULL;

/* set while the backend handles an error: the methods read and write nothing then */
static bool refused = false;

/* the current transaction is to take a transaction identifier before it commits (assign_transaction) */
static bool assignBeforeCommit = false;


static inline jlong get_handle(RelFileLocator locator)
{
    return (jlong) (((uint64) locator.spcOid << 32) | (uint64) locator.relNumber);
}


/*
 * Gives the current transaction an identifier, unless it has one: once it ends, the pages marked by the identifiers
 * up to its own may be used again, as soon as no older transaction runs.
 *
 * A transaction cannot take one in a parallel operation, like a vacuum whose other indexes are vacuumed by parallel
 * workers: it takes one before it commits, once the operation has ended. Near the wraparound of the identifiers it
 * takes none, as it might be refused one, which would make fail a vacuum that is to prevent the wraparound: the pages
 * then wait for a transaction that takes an identifier itself.
 */
static void assign_transaction(void)
{
    if(IsInParallelMode())
        assignBeforeCommit = true;
    else if(TransactionIdPrecedes(ReadNextTransactionId(), TransamVariables->xidWarnLimit))
        (void) GetTopFullTransactionId();
}


static void forget_relations(XactEvent event, void *arg)
{
    if(event == XACT_EVENT_PRE_COMMIT && assignBeforeCommit)
    {
        assignBeforeCommit = false;
        assign_transaction();
    }

    if(event == XACT_EVENT_COMMIT || event == XACT_EVENT_ABORT || event == XACT_EVENT_PREPARE ||
            event == XACT_EVENT_PARALLEL_COMMIT || event == XACT_EVENT_PARALLEL_ABORT)
    {
        relationCount = 0;
        refused = false;
        failure = NULL;
        assignBeforeCommit = false;

        if(failureContext != NULL)
            MemoryContextReset(failureContext);
    }
}


static void forget_failure(SubXactEvent event, SubTransactionId subtransaction, SubTransactionId parent, void *arg)
{
    if(event == SUBXACT_EVENT_ABORT_SUB)
    {
        refused = false;
        failure = NULL;
    }
}


/*
 * Writes out the buffers of the relation of an index, if the database may have pages of its files that the files do
 * not have yet, before the Java side reads the files of the given generation: when the backend reads the files for the
 * first time, which may be after the replay of the log by a standby that was promoted; on a standby, which replays the
 * changes of the files into its buffers, whenever the files have changed; and once more after the promotion of the
 * standby, whose last replayed pages may still be in the buffers. Then the files have every page, as the changes write
 * them into the files directly.
 */
static void prepare_read(RelFileLocator locator, uint64 generation)
{
    FlushedRelation *entry = NULL;
    bool recovery = RecoveryInProgress();

    for(int i = 0; i < flushedCount; i++)
        if(RelFileLocatorEquals(flushed[i].locator, locator))
            entry = &flushed[i];

    if(entry != NULL && (!entry->recovery || (recovery && entry->generation == generation)))
        return;

    SMgrRelation smgr = smgropen(locator, INVALID_PROC_NUMBER);
    FlushRelationsAllBuffers(&smgr, 1);

    if(entry == NULL)
    {
        entry = &flushed[flushedNext];
        flushedNext = (flushedNext + 1) % FLUSHED_RELATIONS;
        flushedCount = Max(flushedCount, flushedNext == 0 ? FLUSHED_RELATIONS : flushedNext);
    }

    entry->locator = locator;
    entry->generation = generation;
    entry->recovery = recovery;
}


/*
 * Prepares the files of an index for reading the given generation (prepare_read). The Java side reads the meta page
 * once more, by which a standby may give it a later generation: storage_read_meta prepares the files for that one.
 */
void storage_prepare_read(Relation index, uint64 generation)
{
    prepare_read(index->rd_locator, generation);
}


/*
 * Writes out the buffers of the relation of an index before a change writes its files: a standby that was promoted may
 * have pages of the files in its buffers that it has not written yet, which would be written over the pages that the
 * change writes.
 */
void storage_prepare_change(Relation index)
{
    FlushRelationBuffers(index);
}


/*
 * Opens the relation of an index for the Java side until the current transaction ends, for a change or for reading,
 * and returns the handle by which the Java side names it.
 */
jlong storage_open(Relation index, bool change)
{
    RelFileLocator locator = index->rd_locator;

    for(int i = 0; i < relationCount; i++)
    {
        if(RelFileLocatorEquals(relations[i].locator, locator))
        {
            relations[i].change |= change;
            relations[i].logged = RelationNeedsWAL(index);

            return get_handle(locator);
        }
    }

    if(unlikely(relationCount == MAX_RELATIONS))
        elog(ERROR, "%s: too many indexes of the access method \"sachem\" are open in the transaction", __func__);

    relations[relationCount++] = (StorageRelation) { .locator = locator, .logged = RelationNeedsWAL(index),
            .change = change, .written = false, .redo = InvalidXLogRecPtr };

    return get_handle(locator);
}


/* the change of the relation of an index has ended: the Java side may only read it from now on */
void storage_end_change(Relation index)
{
    for(int i = 0; i < relationCount; i++)
        if(RelFileLocatorEquals(relations[i].locator, index->rd_locator))
            relations[i].change = false;
}


/* tells the methods to read and write nothing, while the backend handles an error, or lets them work again */
void storage_refuse(bool refuse)
{
    refused = refuse;
}


bool storage_failed(void)
{
    return failure != NULL;
}


/* reports the failure that a method has met; called once the call into the JVM has ended */
void storage_check_failure(void)
{
    if(likely(failure == NULL))
        return;

    ErrorData *error = failure;
    failure = NULL;

    ReThrowError(error);
}


static StorageRelation *find_relation(jlong handle, bool change)
{
    for(int i = 0; i < relationCount; i++)
    {
        if(get_handle(relations[i].locator) == handle)
        {
            if(unlikely(change && !relations[i].change))
                elog(ERROR, "%s: the index is not open for a change", __func__);

            return &relations[i];
        }
    }

    elog(ERROR, "%s: the index is not open in the current transaction", __func__);
}


static void throw_io_exception(JNIEnv *env, const char *message)
{
    if(!(*env)->ExceptionCheck(env))
        (*env)->ThrowNew(env, ioExceptionClass, message);
}


/* whether a method may work now; throws the IOException that says why not */
static bool storage_enter(JNIEnv *env)
{
    if(unlikely(failure != NULL || refused))
    {
        throw_io_exception(env, "the pages of the index are not read nor written after a failure");
        return false;
    }

    return true;
}


/* keeps the failure that a method has met and throws it to the Java side */
static void storage_catch(JNIEnv *env, MemoryContext context, uint32 holdoff)
{
    MemoryContextSwitchTo(failureContext);
    ErrorData *error = CopyErrorData();
    FlushErrorState();
    MemoryContextSwitchTo(context);

    /* the error has reset the count of the holdoffs of the interrupts */
    InterruptHoldoffCount = holdoff;

    if(failure == NULL)
        failure = error;

    throw_io_exception(env, error->message);
}


/*
 * The frame of a method that calls the database: the interrupts are held off, and a failure of the database is caught
 * and thrown to the Java side.
 */
#define STORAGE_TRY() \
    do \
    { \
        MemoryContext storageContext = CurrentMemoryContext; \
        uint32 storageHoldoff = InterruptHoldoffCount; \
        bool storageFailed = false; \
        HOLD_INTERRUPTS(); \
        PG_TRY(); \
        {

#define STORAGE_END_TRY() \
        } \
        PG_CATCH(); \
        { \
            storage_catch(env, storageContext, storageHoldoff); \
            storageFailed = true; \
        } \
        PG_END_TRY(); \
        if(!storageFailed) \
            RESUME_INTERRUPTS(); \
    } \
    while(0)


static jint JNICALL storage_get_page_size(JNIEnv *env, jclass clazz)
{
    return PAGE_DATA_SIZE;
}


static jint JNICALL storage_get_segment_pages(JNIEnv *env, jclass clazz)
{
    return RELSEG_SIZE;
}


static jint JNICALL storage_get_block_size(JNIEnv *env, jclass clazz)
{
    return BLCKSZ;
}


/*
 * The path of the first file of the relation, which the Java side maps into its memory to read the pages. A relation
 * larger than a file has more of them, each with the number of the file after a dot.
 */
static jstring JNICALL storage_get_path(JNIEnv *env, jclass clazz, jlong handle)
{
    jstring result = NULL;

    if(!storage_enter(env))
        return NULL;

    STORAGE_TRY();
    {
        StorageRelation *relation = find_relation(handle, false);

        #if PG_VERSION_NUM >= 180000
        RelPathStr path = relpathperm(relation->locator, MAIN_FORKNUM);
        char *full = psprintf("%s/%s", DataDir, path.str);
        #else
        char *full = psprintf("%s/%s", DataDir, relpathperm(relation->locator, MAIN_FORKNUM));
        #endif

        result = (*env)->NewStringUTF(env, full);
        pfree(full);
    }
    STORAGE_END_TRY();

    return result;
}


/*
 * Writes pages into the files of the relation directly, bypassing the buffers, as a bulk write of the database does:
 * logged first, by records with the full images of up to WRITTEN_PAGES pages, without waiting for the log to be
 * flushed, as the pages are free ones, which no commit of the files that a crash could restore has, and then written.
 * A page that the relation does not have yet is added to it, which takes that the pages before it are there. Once the
 * files are committed, the relation is synchronized by the next checkpoint, or at once when a checkpoint has begun since
 * the change wrote its first page, as a crash would not replay the log before it (storage_sync).
 */
static void JNICALL storage_write(JNIEnv *env, jclass clazz, jlong handle, jint block, jint count, jbyteArray source,
        jint offset, jint length)
{
    static PGIOAlignedBlock pages[WRITTEN_PAGES];

    if(!storage_enter(env))
        return;

    STORAGE_TRY();
    {
        StorageRelation *relation = find_relation(handle, true);
        SMgrRelation smgr = smgropen(relation->locator, INVALID_PROC_NUMBER);
        BlockNumber blocks = smgrnblocks(smgr, MAIN_FORKNUM);

        if(!relation->written)
        {
            relation->redo = GetRedoRecPtr();
            relation->written = true;
        }

        for(int done = 0; done < count;)
        {
            int taken = Min(count - done, WRITTEN_PAGES);
            BlockNumber numbers[WRITTEN_PAGES];
            Page images[WRITTEN_PAGES];

            for(int i = 0; i < taken; i++)
            {
                Page page = pages[i].data;
                int64 position = (int64) (done + i) * PAGE_DATA_SIZE;
                int size = (int) Min((int64) PAGE_DATA_SIZE, length - position);

                PageInit(page, BLCKSZ, 0);

                if(size > 0)
                    (*env)->GetByteArrayRegion(env, source, offset + position, size, (jbyte *) page + PAGE_DATA_OFFSET);

                /* what lies between pd_lower and pd_upper is taken for unused and is not written to the log */
                ((PageHeader) page)->pd_lower = PAGE_DATA_OFFSET + Max(size, 0);

                numbers[i] = block + done + i;
                images[i] = page;
            }

            if(unlikely((*env)->ExceptionCheck(env)))
                elog(ERROR, "%s: the source does not have the pages", __func__);

            if(relation->logged)
                log_newpages(&relation->locator, MAIN_FORKNUM, taken, numbers, images, true);

            for(int i = 0; i < taken; i++)
            {
                PageSetChecksumInplace(images[i], numbers[i]);

                if(numbers[i] >= blocks)
                {
                    if(unlikely(numbers[i] > blocks))
                        elog(ERROR, "%s: page %u is written beyond the end of the relation, %u", __func__, numbers[i],
                                blocks);

                    smgrextend(smgr, MAIN_FORKNUM, numbers[i], images[i], true);
                    blocks++;
                }
                else
                {
                    smgrwrite(smgr, MAIN_FORKNUM, numbers[i], images[i], true);
                }
            }

            done += taken;
        }
    }
    STORAGE_END_TRY();
}


/* makes the pages that a change has written into the files durable, as the commit of the files needs */
static void storage_sync(StorageRelation *relation)
{
    if(!relation->written)
        return;

    SMgrRelation smgr = smgropen(relation->locator, INVALID_PROC_NUMBER);

    /* no checkpoint may begin between the reading of its start and the registration */
    Assert((MyProc->delayChkptFlags & DELAY_CHKPT_START) == 0);
    MyProc->delayChkptFlags |= DELAY_CHKPT_START;

    if(relation->logged && relation->redo != GetRedoRecPtr())
    {
        MyProc->delayChkptFlags &= ~DELAY_CHKPT_START;
        smgrimmedsync(smgr, MAIN_FORKNUM);
    }
    else
    {
        smgrregistersync(smgr, MAIN_FORKNUM);
        MyProc->delayChkptFlags &= ~DELAY_CHKPT_START;
    }

    relation->written = false;
}


static jint JNICALL storage_blocks(JNIEnv *env, jclass clazz, jlong handle)
{
    BlockNumber blocks = 0;

    if(!storage_enter(env))
        return 0;

    STORAGE_TRY();
    {
        StorageRelation *relation = find_relation(handle, false);
        blocks = smgrnblocks(smgropen(relation->locator, INVALID_PROC_NUMBER), MAIN_FORKNUM);
    }
    STORAGE_END_TRY();

    return (jint) blocks;
}


static jlongArray JNICALL storage_read_meta(JNIEnv *env, jclass clazz, jlong handle)
{
    jlongArray result = NULL;

    if(!storage_enter(env))
        return NULL;

    STORAGE_TRY();
    {
        StorageRelation *relation = find_relation(handle, false);

        Buffer buffer = ReadBufferWithoutRelcache(relation->locator, MAIN_FORKNUM, META_BLOCK, RBM_NORMAL, NULL, true);
        LockBuffer(buffer, BUFFER_LOCK_SHARE);
        SachemMetaPage meta = *(SachemMetaPage *) PageGetContents(BufferGetPage(buffer));
        UnlockReleaseBuffer(buffer);

        if(unlikely(meta.magic != META_MAGIC || meta.version != META_VERSION))
            ereport(ERROR, (errcode(ERRCODE_INDEX_CORRUPTED),
                    errmsg("the relation has no meta page that this version of the access method \"sachem\" reads")));

        /*
         * A standby replays the pages of a generation into its buffers before its meta page, so the generation that
         * the Java side finds here may be a later one than that for which the backend has prepared the files.
         */
        prepare_read(relation->locator, meta.generation);

        jlong values[4] = { (jlong) meta.generation, meta.list == InvalidBlockNumber ? -1 : (jlong) meta.list,
                (jlong) meta.listLength, (jlong) meta.end };

        result = (*env)->NewLongArray(env, 4);

        if(result != NULL)
            (*env)->SetLongArrayRegion(env, result, 0, 4, values);
    }
    STORAGE_END_TRY();

    return result;
}


/*
 * Commits the files: the pages written by the change are made durable, and the meta page is written, logged by its
 * full image, which is small, as its unused part is left out.
 *
 * The pages that the commit gives back are marked by the next transaction identifier, which no transaction older than
 * the commit has, and are used again once a transaction holding that identifier or a later one has ended and no older
 * one runs. A change that has no transaction identifier, like that of a vacuum, takes one, so that its end lets the
 * pages be used again even when nothing else takes an identifier meanwhile (see assign_transaction).
 */
static void JNICALL storage_write_meta(JNIEnv *env, jclass clazz, jlong handle, jlong generation, jint list,
        jlong length, jint end)
{
    if(!storage_enter(env))
        return;

    STORAGE_TRY();
    {
        StorageRelation *relation = find_relation(handle, true);

        storage_sync(relation);

        Buffer buffer = ReadBufferWithoutRelcache(relation->locator, MAIN_FORKNUM, META_BLOCK, RBM_NORMAL, NULL, true);
        LockBuffer(buffer, BUFFER_LOCK_EXCLUSIVE);

        Page page = BufferGetPage(buffer);
        SachemMetaPage *meta = (SachemMetaPage *) PageGetContents(page);

        if(unlikely(meta->magic != META_MAGIC || meta->version != META_VERSION))
            elog(ERROR, "%s: the relation has no meta page", __func__);

        START_CRIT_SECTION();

        meta->generation = generation;
        meta->list = list < 0 ? InvalidBlockNumber : (BlockNumber) list;
        meta->listLength = length;
        meta->end = (BlockNumber) end;

        MarkBufferDirty(buffer);

        if(relation->logged)
        {
            XLogBeginInsert();
            XLogRegisterBuffer(0, buffer, REGBUF_FORCE_IMAGE | REGBUF_STANDARD);
            PageSetLSN(page, XLogInsert(RM_XLOG_ID, XLOG_FPI));
        }

        END_CRIT_SECTION();

        UnlockReleaseBuffer(buffer);

        assign_transaction();
    }
    STORAGE_END_TRY();
}


static void JNICALL storage_assign_transaction(JNIEnv *env, jclass clazz)
{
    if(!storage_enter(env))
        return;

    STORAGE_TRY();
    {
        assign_transaction();
    }
    STORAGE_END_TRY();
}


static jlong JNICALL storage_next_transaction(JNIEnv *env, jclass clazz)
{
    uint64 transaction = 0;

    if(!storage_enter(env))
        return 0;

    STORAGE_TRY();
    {
        transaction = U64FromFullTransactionId(ReadNextFullTransactionId());
    }
    STORAGE_END_TRY();

    return (jlong) transaction;
}


/*
 * Tells whether a relation of the database still has the files of a handle: the searchers of the indexes whose
 * relations have got other files or have been dropped are closed, which unmaps the files.
 */
static jboolean JNICALL storage_is_live(JNIEnv *env, jclass clazz, jlong handle)
{
    bool live = true;

    if(!storage_enter(env))
        return JNI_TRUE;

    STORAGE_TRY();
    {
        Oid tablespace = (Oid) ((uint64) handle >> 32);
        RelFileNumber number = (RelFileNumber) ((uint64) handle & 0xFFFFFFFF);

        live = OidIsValid(RelidByRelfilenumber(tablespace, number));
    }
    STORAGE_END_TRY();

    return live ? JNI_TRUE : JNI_FALSE;
}


static jboolean JNICALL storage_is_removable(JNIEnv *env, jclass clazz, jlong transaction)
{
    bool removable = false;

    if(!storage_enter(env))
        return JNI_FALSE;

    STORAGE_TRY();
    {
        removable = GlobalVisCheckRemovableFullXid(NULL, FullTransactionIdFromU64((uint64) transaction));
    }
    STORAGE_END_TRY();

    return removable ? JNI_TRUE : JNI_FALSE;
}


/*
 * Writes into the log that the pages given back up to the given transaction are used again. A standby has to cancel
 * the queries that could still read them before it replays their writes, which the record of an index of the type
 * btree that reuses a page tells it: its replay does nothing else, and it has no page of its own.
 *
 * As a page written into the files may reach the disk before the log does, the log is flushed as well: the commit that
 * has given the pages back has to be on the disk by then, so that a crash cannot bring back a commit whose files have
 * them.
 */
static void JNICALL storage_log_reuse(JNIEnv *env, jclass clazz, jlong handle, jlong transaction)
{
    if(!storage_enter(env))
        return;

    STORAGE_TRY();
    {
        StorageRelation *relation = find_relation(handle, true);

        if(relation->logged)
        {
            if(XLogStandbyInfoActive())
            {
                xl_btree_reuse_page record = { .locator = relation->locator, .block = META_BLOCK,
                        .snapshotConflictHorizon = FullTransactionIdFromU64((uint64) transaction),
                        .isCatalogRel = false };

                XLogBeginInsert();
                XLogRegisterData((char *) &record, SizeOfBtreeReusePage);
                XLogInsert(RM_BTREE_ID, XLOG_BTREE_REUSE_PAGE);
            }

            XLogFlush(GetXLogInsertRecPtr());
        }
    }
    STORAGE_END_TRY();
}


static jboolean JNICALL storage_is_query_cancelled(JNIEnv *env, jclass clazz)
{
    return QUERY_CANCEL_PENDING() ? JNI_TRUE : JNI_FALSE;
}


/*
 * Registers the native methods of the class RelationPages and tells the Java side which thread is that of the
 * backend; called by that thread once the JVM has started.
 */
void storage_init(JNIEnv *env)
{
    if(initialized)
        return;

    if(!registered)
    {
        failureContext = AllocSetContextCreate(TopMemoryContext, "sachem storage failure", ALLOCSET_SMALL_SIZES);

        RegisterXactCallback(forget_relations, NULL);
        RegisterSubXactCallback(forget_failure, NULL);

        registered = true;
    }

    jclass exceptionClass = (*env)->FindClass(env, "java/io/IOException");

    if(exceptionClass == NULL)
        return;

    ioExceptionClass = (jclass) (*env)->NewGlobalRef(env, exceptionClass);
    (*env)->DeleteLocalRef(env, exceptionClass);

    jclass pagesClass = (*env)->FindClass(env, "cz/iocb/sachem/lucene/RelationPages");

    if(pagesClass == NULL)
        return;

    JNINativeMethod methods[] =
    {
        { "getPageSize", "()I", storage_get_page_size },
        { "getSegmentPages", "()I", storage_get_segment_pages },
        { "getBlockSize", "()I", storage_get_block_size },
        { "getPath", "(J)Ljava/lang/String;", storage_get_path },
        { "write", "(JII[BII)V", storage_write },
        { "blocks", "(J)I", storage_blocks },
        { "readMeta", "(J)[J", storage_read_meta },
        { "writeMeta", "(JJIJI)V", storage_write_meta },
        { "nextTransaction", "()J", storage_next_transaction },
        { "assignTransaction", "()V", storage_assign_transaction },
        { "isRemovable", "(J)Z", storage_is_removable },
        { "logReuse", "(JJ)V", storage_log_reuse },
        { "isQueryCancelled", "()Z", storage_is_query_cancelled },
        { "isLive", "(J)Z", storage_is_live }
    };

    if((*env)->RegisterNatives(env, pagesClass, methods, lengthof(methods)) != 0)
        return;

    (*env)->DeleteLocalRef(env, pagesClass);

    jclass threadClass = (*env)->FindClass(env, "cz/iocb/sachem/lucene/BackendThread");

    if(threadClass == NULL)
        return;

    jmethodID attachMethod = (*env)->GetStaticMethodID(env, threadClass, "attach", "()V");

    if(attachMethod == NULL)
        return;

    (*env)->CallStaticVoidMethod(env, threadClass, attachMethod);
    (*env)->DeleteLocalRef(env, threadClass);

    initialized = true;
}
