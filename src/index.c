/*
 * The index access method "sachem": an index of the molecules of a column, which the database creates, searches and
 * drops like any other index, whereas the molecules are indexed and searched by the Lucene indexes of the Java side.
 *
 * The relation of an index holds a single page, the meta page, which names the directory holding the Lucene files of
 * the index. The documents of the Lucene index are keyed by the addresses of the rows (tids) and there is one for
 * every version of a row, like the entries of any other index of the database: a scan returns the addresses of all
 * versions matching its query and the database itself decides which of them the snapshot of the scan sees.
 *
 * An index may include one more column of the table, of the type integer: the identifiers of the rows, which the
 * search functions of the extension return for the rows they find in the index (INCLUDE (id)), and which a scan
 * returns by itself for a query that needs nothing else of the table (an index-only scan).
 *
 * The rows that a transaction adds to the table are collected into a batch, and the batch is written into the Lucene
 * files and committed there before the transaction commits, or sooner when it grows large or when the transaction
 * searches the index meanwhile: others do not see the rows before that, so they do not miss their documents. The files
 * so hold the documents of all rows that any transaction can see; those of the rows of a transaction that is rolled
 * back after they were written stay until the rows themselves are removed. Before the files are committed, the log of
 * the database is flushed as far as the transaction has written it: no document so outlives a crash that would take
 * its row from the table and leave the address of the row to another one. One backend changes the files at a time, and
 * a counter in the meta page, the generation, is raised with every commit of theirs, which tells the backends having
 * the files open to take the changes over.
 *
 * The documents of the rows that the table has got rid of are removed when the table is vacuumed: all addresses of the
 * index are read and the documents of those that the vacuum says to be dead are removed and the removal committed,
 * before the vacuum lets the addresses be given to other rows. A backend that still has the files open as they were
 * may find such an address afterwards. That is safe for the scans of the access method, which the snapshots of the
 * queries decide the visibility of: a row that gets the address later is one that such a snapshot does not see.
 *
 * It is not safe where a row is taken for seen without being looked up in the table, because the visibility map says
 * its page to be visible to all, as the search functions and the index-only scans do: the address of a removed row may
 * lie on such a page by then. A vacuum notes the removal of the documents in the meta page before it lets the pages of
 * the rows become visible to all, so the map is believed only when the generation of the meta page, read after the
 * map, is still the one that the files were opened for (search_visible_table, check_hits).
 */
#include <postgres.h>
#include <access/amapi.h>
#include <access/generic_xlog.h>
#include <access/genam.h>
#include <access/relation.h>
#include <access/reloptions.h>
#include <access/relscan.h>
#include <access/table.h>
#include <access/tableam.h>
#include <access/visibilitymap.h>
#include <access/transam.h>
#include <access/xact.h>
#include <access/xlog.h>
#include <catalog/pg_class.h>
#include <catalog/namespace.h>
#include <catalog/pg_type.h>
#include <catalog/index.h>
#include <commands/vacuum.h>
#include <executor/executor.h>
#include <miscadmin.h>
#include <nodes/makefuncs.h>
#include <nodes/miscnodes.h>
#include <nodes/pathnodes.h>
#include <nodes/supportnodes.h>
#include <optimizer/cost.h>
#include <optimizer/optimizer.h>
#include <optimizer/pathnode.h>
#include <optimizer/paths.h>
#include <parser/parse_func.h>
#include <parser/parsetree.h>
#include <pgstat.h>
#include <storage/bufmgr.h>
#include <storage/bufpage.h>
#include <storage/fd.h>
#include <storage/lmgr.h>
#include <utils/acl.h>
#include <utils/regproc.h>
#include <utils/tuplestore.h>
#include <utils/varlena.h>
#include <utils/lsyscache.h>
#include <utils/memutils.h>
#include <utils/rel.h>
#include <utils/selfuncs.h>
#include <utils/snapmgr.h>
#include <utils/syscache.h>
#include <limits.h>
#include "index.h"
#include "indexer.h"
#include "java.h"
#include "sachem.h"
#include "search.h"


#if PG_VERSION_NUM < 170000
#error "the access method of sachem requires PostgreSQL 17 or newer"
#endif


#define META_BLOCK                  0
#define META_MAGIC                  0x53414348
#define META_VERSION                2

/* the names of the directories: the number of a directory and the transaction that has made it */
#define DIRECTORY_NAME_FORMAT       "index-%016" PRIx64 "-%016" PRIx64

/* the strategies of the operator class: the numbers of its operators */
#define SUBSTRUCTURE_STRATEGY       1
#define SIMILARITY_STRATEGY         2

/* a batch of added rows is written once it has so many rows or bytes of molecules */
#define BATCH_ROWS                  16384
#define BATCH_SIZE                  (64 * 1024 * 1024)

/* the addresses of an index are read by so many at a time when its dead rows are looked for */
#define VACUUM_KEYS                 65536

/* so many addresses of dead rows are collected before their documents are removed */
#define VACUUM_DEAD_KEYS            1048576

/* an index-only scan checks so many of its rows at a time for being seen by its query */
#define CHECKED_ROWS                1024

/* the visibility map is read whole for so many rows per page of it, as that costs what asking it about the rows does */
#define ROWS_PER_MAP_PAGE           16

/* a scan of a substructure condition first probes its index for so many rows, which may be all that is read of it */
#define PROBED_ROWS                 4096

/* the selectivity of the predicates, which is that the planner takes for the operators (contsel) */
#define PREDICATE_SELECTIVITY       0.001

#define DEFAULT_THREADS             4
#define DEFAULT_SEGMENTS            4

/*
 * The molecules buffered before they are written are limited by their memory alone, unless an index says otherwise: a
 * limit of their number is shared by the threads writing them, and a small one leaves the threads with segments that
 * are too small to be merged well.
 */
#define DEFAULT_BUFFERED_DOCS       0
#define DEFAULT_BUFFER_SIZE         64.0


/*
 * The meta page of an index. The directory of the Lucene files is named by a random number and not by the relation,
 * as the database gives a relation other files without telling the access method (ALTER INDEX ... SET TABLESPACE
 * copies the pages into them), whereas an index built anew (REINDEX, TRUNCATE) gets a new meta page and so a directory
 * of its own.
 */
typedef struct
{
    uint32 magic;
    uint32 version;
    uint64 directory;
    uint64 creator;         /* the transaction that has made the directory */
    uint64 generation;      /* the marks of the last commit of the Lucene files that the page was told of */
    uint64 token;
}
SachemMetaPage;


/* the options of an index (WITH (...)), as the database parses them */
typedef struct
{
    int32 vl_len_;          /* varlena header (do not touch directly!) */
    int threads;
    int segments;
    int bufferedDocs;
    double bufferSize;
}
SachemOptions;


typedef struct
{
    jobject indexer;
    bool identifiers;       /* the index includes the identifiers of the rows */
    MemoryContext context;  /* reset after every row */
    double indexed;
    uint64 warnings;
    uint64 errors;
}
SachemBuild;


/* a row added to the table of an index */
typedef struct
{
    int64 key;
    int64 id;
    SubTransactionId subtransaction;
    bool validated;             /* added by the validation of an index built concurrently, not by the transaction */
    Size length;
    char *molfile;
}
SachemRow;


/* the rows that the current transaction has added to the table of an index and not yet written into its files */
typedef struct SachemBatch
{
    Oid index;
    RelFileNumber storage;  /* the files of the relation of the index when the rows were added */
    MemoryContext context;  /* holds the molecules of the rows */
    SachemRow *rows;
    int count;
    Size size;
    struct SachemBatch *next;
}
SachemBatch;


/* a row found by an index-only scan: its address and the identifier that the index keeps for it */
typedef struct
{
    int64 key;
    int64 id;
}
SachemHit;


typedef struct
{
    MemoryContext context;  /* holds the result of the search */
    bool searched;
    uint64 count;
    uint64 position;
    int64 *keys;            /* the addresses of the found rows in their order */

    /*
     * A scan may only probe its index at first: the rows of the addresses below the bound were found then, and the
     * index is searched for the others once those are returned. A search that does not probe covers all addresses.
     */
    int64 covered;

    /*
     * An index-only scan has the found rows with their identifiers instead, in the order of their addresses. The rows
     * are checked for being seen by the query, by parts as the scan goes on: the rows that are seen are moved to the
     * start of the array, from where they are returned.
     */
    SachemHit *hits;
    uint64 checked;         /* the number of the rows that were checked */
    uint64 seen;            /* the number of those of them that the query sees */
    uint64 generation;      /* of the files of the index when they were opened */
    bool changed;           /* the files have changed since, so the visibility map vouches for nothing */

    /* what an index-only scan needs to check its rows and to return them, made when it is needed first */
    MemoryContext owner;    /* the memory context of the scan */
    Buffer map;
    IndexFetchTableData *fetch;
    TupleTableSlot *slot;
    IndexTuple tuple;       /* the columns of a row that has an identifier, which is set before it is returned */
    IndexTuple empty;       /* the columns of a row without one */
}
SachemScan;


static void finish_transaction(XactEvent event, void *arg);
static void finish_subtransaction(SubXactEvent event, SubTransactionId subtransaction, SubTransactionId parent, void *arg);
static void consider_index_only_scans(PlannerInfo *root, RelOptInfo *rel, Index rti, RangeTblEntry *rte);
static void sachem_costestimate(PlannerInfo *root, IndexPath *path, double loopCount, Cost *indexStartupCost,
        Cost *indexTotalCost, Selectivity *indexSelectivity, double *indexCorrelation, double *indexPages);
static bool is_all_visible(Relation table);


static relopt_kind optionKind;

/* the batches of the current transaction, which live in its memory context */
static SachemBatch *batches = NULL;

/* the hook of the planner that was set when this library was loaded */
static set_rel_pathlist_hook_type previousPathlistHook = NULL;

static const relopt_parse_elt optionTable[] =
{
    { .optname = "threads", .opttype = RELOPT_TYPE_INT, .offset = offsetof(SachemOptions, threads) },
    { .optname = "segments", .opttype = RELOPT_TYPE_INT, .offset = offsetof(SachemOptions, segments) },
    { .optname = "buffered_docs", .opttype = RELOPT_TYPE_INT, .offset = offsetof(SachemOptions, bufferedDocs) },
    { .optname = "buffer_size", .opttype = RELOPT_TYPE_REAL, .offset = offsetof(SachemOptions, bufferSize) }
};


#define ST_SORT sort_keys
#define ST_ELEMENT_TYPE int64
#define ST_COMPARE(a, b) (*(a) < *(b) ? -1 : (*(a) > *(b) ? 1 : 0))
#define ST_SCOPE static
#define ST_DEFINE
#include <lib/sort_template.h>

#define ST_SORT sort_hits
#define ST_ELEMENT_TYPE SachemHit
#define ST_COMPARE(a, b) ((a)->key < (b)->key ? -1 : ((a)->key > (b)->key ? 1 : 0))
#define ST_SCOPE static
#define ST_DEFINE
#include <lib/sort_template.h>


void sachem_index_init(void)
{
    optionKind = add_reloption_kind();

    add_int_reloption(optionKind, "threads", "Number of threads searching the index",
            DEFAULT_THREADS, 1, 1024, ShareUpdateExclusiveLock);

    add_int_reloption(optionKind, "segments", "Number of segments the index is merged into",
            DEFAULT_SEGMENTS, 1, 1024, ShareUpdateExclusiveLock);

    add_int_reloption(optionKind, "buffered_docs", "Number of molecules buffered before they are written, zero for no limit",
            DEFAULT_BUFFERED_DOCS, 0, INT_MAX, ShareUpdateExclusiveLock);

    add_real_reloption(optionKind, "buffer_size", "Megabytes of molecules buffered before they are written, zero for no limit",
            DEFAULT_BUFFER_SIZE, 0, 65536, ShareUpdateExclusiveLock);

    RegisterXactCallback(finish_transaction, NULL);
    RegisterSubXactCallback(finish_subtransaction, NULL);

    previousPathlistHook = set_rel_pathlist_hook;
    set_rel_pathlist_hook = consider_index_only_scans;
}


static bytea *sachem_options(Datum reloptions, bool validate)
{
    SachemOptions *options = (SachemOptions *) build_reloptions(reloptions, validate, optionKind, sizeof(SachemOptions),
            optionTable, lengthof(optionTable));

    /* the indexer has to be told by one of the limits when to write what it buffers */
    if(validate && options != NULL && options->bufferedDocs == 0 && options->bufferSize == 0)
        ereport(ERROR, (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                errmsg("buffered_docs and buffer_size cannot both be zero")));

    return (bytea *) options;
}


static SachemOptions get_options(Relation index)
{
    if(index->rd_options != NULL)
        return *(SachemOptions *) index->rd_options;

    return (SachemOptions) { .threads = DEFAULT_THREADS, .segments = DEFAULT_SEGMENTS,
        .bufferedDocs = DEFAULT_BUFFERED_DOCS, .bufferSize = DEFAULT_BUFFER_SIZE };
}


static inline int64 tid_to_key(ItemPointer tid)
{
    return ((int64) ItemPointerGetBlockNumber(tid) << 16) | ItemPointerGetOffsetNumber(tid);
}


static inline void key_to_tid(int64 key, ItemPointer tid)
{
    ItemPointerSet(tid, (BlockNumber) (key >> 16), (OffsetNumber) (key & 0xffff));
}


/*
 * The directories of the indexes of the access method lie next to those of the indexes of the configuration, which
 * are named by the names of their indexes: a hyphen, which no such name can have, keeps the two kinds apart. The name
 * of a directory has its number and the transaction that has made it: a directory that no index has is that of an
 * index being built for as long as that transaction runs, and can be removed afterwards.
 */
static char *get_directory_name(const SachemMetaPage *meta)
{
    return psprintf(DIRECTORY_NAME_FORMAT, meta->directory, meta->creator);
}


static char *get_directory_path(const SachemMetaPage *meta)
{
    return psprintf("%s/%s", get_database_path(), get_directory_name(meta));
}


static uint64 new_number(void)
{
    uint64 number;

    if(unlikely(!pg_strong_random(&number, sizeof(number))))
        elog(ERROR, "%s: pg_strong_random() failed", __func__);

    return number;
}


/*
 * Creates the directory of an index that is being built, which the meta data name then.
 */
static void create_directory(SachemMetaPage *meta)
{
    make_directory(psprintf("%s/sachem_indexes", DataDir));
    make_directory(get_database_path());

    meta->creator = U64FromFullTransactionId(GetTopFullTransactionId());

    for(int attempt = 0; attempt < 16; attempt++)
    {
        meta->directory = new_number();

        char *path = get_directory_path(meta);

        if(likely(mkdir(path, S_IRUSR | S_IWUSR | S_IXUSR) == 0))
            return;

        if(unlikely(errno != EEXIST))
            ereport(ERROR, (errcode_for_file_access(), errmsg("could not create directory \"%s\": %m", path)));
    }

    elog(ERROR, "%s: no unused name of a directory was found", __func__);
}


/*
 * Writes the meta page of a new index, which becomes the first page of its relation.
 */
static void write_meta_page(Relation index, const SachemMetaPage *meta)
{
    Buffer buffer = ExtendBufferedRel(BMR_REL(index), MAIN_FORKNUM, NULL, EB_LOCK_FIRST);

    if(unlikely(BufferGetBlockNumber(buffer) != META_BLOCK))
        elog(ERROR, "index \"%s\" already contains data", RelationGetRelationName(index));

    GenericXLogState *state = GenericXLogStart(index);
    Page page = GenericXLogRegisterBuffer(state, buffer, GENERIC_XLOG_FULL_IMAGE);

    PageInit(page, BLCKSZ, 0);

    SachemMetaPage *data = (SachemMetaPage *) PageGetContents(page);
    *data = *meta;

    /* what lies between pd_lower and pd_upper is taken for unused and is not written to the log */
    ((PageHeader) page)->pd_lower = (char *) data + sizeof(SachemMetaPage) - (char *) page;

    GenericXLogFinish(state);
    UnlockReleaseBuffer(buffer);
}


/*
 * Reads the meta page of an index, if the relation has one that this version of the access method reads; with the
 * position in the log at which the page was changed last, when asked for it.
 */
static bool try_read_meta_page(Relation index, SachemMetaPage *meta, XLogRecPtr *lsn)
{
    if(RelationGetNumberOfBlocks(index) == 0)
        return false;

    Buffer buffer = ReadBuffer(index, META_BLOCK);
    LockBuffer(buffer, BUFFER_LOCK_SHARE);

    Page page = BufferGetPage(buffer);
    *meta = *(SachemMetaPage *) PageGetContents(page);

    if(lsn != NULL)
        *lsn = PageGetLSN(page);

    UnlockReleaseBuffer(buffer);

    return meta->magic == META_MAGIC && meta->version == META_VERSION;
}


static SachemMetaPage read_meta_page(Relation index, XLogRecPtr *lsn)
{
    SachemMetaPage meta;

    if(unlikely(!try_read_meta_page(index, &meta, lsn)))
        ereport(ERROR, (errcode(ERRCODE_INDEX_CORRUPTED), errmsg("index \"%s\" has no meta page that this version "
                "of the access method \"sachem\" reads", RelationGetRelationName(index)),
                errhint("REINDEX builds the index anew.")));

    return meta;
}


/*
 * Notes in the meta page the marks of the commit that the files of an index have got: its generation and its token.
 */
static void raise_generation(Relation index, uint64 generation, uint64 token)
{
    Buffer buffer = ReadBuffer(index, META_BLOCK);
    LockBuffer(buffer, BUFFER_LOCK_EXCLUSIVE);

    GenericXLogState *state = GenericXLogStart(index);
    SachemMetaPage *meta = (SachemMetaPage *) PageGetContents(GenericXLogRegisterBuffer(state, buffer, 0));

    meta->generation = generation;
    meta->token = token;

    GenericXLogFinish(state);
    UnlockReleaseBuffer(buffer);
}


static void raise_foreign_files(Relation index)
{
    ereport(ERROR, (errcode(ERRCODE_INDEX_CORRUPTED),
            errmsg("the files of index \"%s\" do not belong to the state that the database has", RelationGetRelationName(index)),
            errhint("The files of the indexes are not logged: files restored from another copy or time than the database "
                    "are of no use. REINDEX builds the index anew.")));
}


static void check_files(Relation index, const char *path)
{
    if(unlikely(!directory_exists(path)))
        ereport(ERROR, (errcode(ERRCODE_UNDEFINED_FILE),
                errmsg("the files of index \"%s\" are missing", RelationGetRelationName(index)),
                errhint("The files of the indexes are neither logged nor dumped; REINDEX builds an index anew.")));
}


/*
 * Counts what the indexer has said about the molecules since it was asked last: the warnings about the molecules that
 * are indexed all the same, and the reasons why the others are left out. The molecules are indexed by the threads of
 * the indexer, so a message comes some time after its molecule was given; all have come once the indexer has committed.
 */
static void count_messages(Relation index, jobject indexer, uint64 *warnings, uint64 *errors)
{
    int count;
    IndexerMessage *messages = indexer_get_messages(indexer, &count);

    for(int i = 0; i < count; i++)
    {
        if(strncmp(messages[i].message, "warning:", 8) == 0)
            (*warnings)++;
        else
            (*errors)++;

        elog(DEBUG1, "index \"%s\", row (%u,%u): %s", RelationGetRelationName(index), (uint32) (messages[i].key >> 16),
                (uint32) (messages[i].key & 0xffff), messages[i].message);

        pfree(messages[i].message);
    }

    pfree(messages);
}


static void report_messages(Relation index, uint64 warnings, uint64 errors)
{
    if(errors > 0)
        ereport(NOTICE, (errmsg_plural("index \"%s\" leaves out %lu molecule that cannot be indexed",
                "index \"%s\" leaves out %lu molecules that cannot be indexed", errors,
                RelationGetRelationName(index), (unsigned long) errors)));

    if(warnings > 0)
        ereport(NOTICE, (errmsg_plural("index \"%s\" has %lu molecule indexed with a warning",
                "index \"%s\" has %lu molecules indexed with a warning", warnings,
                RelationGetRelationName(index), (unsigned long) warnings)));
}


/*
 * Tells whether an index includes the identifiers of its rows, and refuses what else an index could include.
 */
static bool has_identifiers(Relation index)
{
    TupleDesc desc = RelationGetDescr(index);

    if(desc->natts == 1)
        return false;

    if(desc->natts > 2 || TupleDescAttr(desc, 1)->atttypid != INT4OID)
        ereport(ERROR, (errcode(ERRCODE_FEATURE_NOT_SUPPORTED),
                errmsg("access method \"sachem\" supports one included column, of the type integer"),
                errhint("The included column gives the identifiers that the search functions return for the found rows.")));

    return true;
}


static void build_callback(Relation index, ItemPointer tid, Datum *values, bool *isnull, bool tupleIsAlive, void *data)
{
    SachemBuild *state = (SachemBuild *) data;

    /* a row without a molecule matches no query, so it has no document */
    if(isnull[0])
        return;

    MemoryContext old = MemoryContextSwitchTo(state->context);

    struct varlena *molfile = PG_DETOAST_DATUM_PACKED(values[0]);
    int64 id = state->identifiers && !isnull[1] ? DatumGetInt32(values[1]) : INDEXER_NO_ID;

    bool messages = indexer_add(state->indexer, tid_to_key(tid), id, VARDATA_ANY(molfile), VARSIZE_ANY_EXHDR(molfile));

    state->indexed++;

    if(unlikely(messages))
        count_messages(index, state->indexer, &state->warnings, &state->errors);

    MemoryContextSwitchTo(old);
    MemoryContextReset(state->context);
}


/*
 * Builds an index from the rows of its table: the Lucene files in a new directory, then the meta page naming it. The
 * files are complete and synchronized to the disk before the meta page is written, so the page never names files that
 * a crash could leave incomplete. A build that fails removes its directory; that of a build whose transaction is
 * rolled back later is removed by a vacuum, like those of the indexes that are dropped or built anew.
 */
static IndexBuildResult *sachem_build(Relation heap, Relation index, IndexInfo *indexInfo)
{
    if(index->rd_rel->relpersistence != RELPERSISTENCE_PERMANENT)
        ereport(ERROR, (errcode(ERRCODE_FEATURE_NOT_SUPPORTED),
                errmsg("access method \"sachem\" does not support temporary and unlogged tables")));

    if(unlikely(RelationGetNumberOfBlocks(index) != 0))
        elog(ERROR, "index \"%s\" already contains data", RelationGetRelationName(index));

    SachemOptions options = get_options(index);
    SachemMetaPage meta = { .magic = META_MAGIC, .version = META_VERSION, .generation = 1, .token = new_number() };

    create_directory(&meta);

    char *path = get_directory_path(&meta);

    SachemBuild state = { .indexer = NULL, .identifiers = has_identifiers(index), .indexed = 0, .warnings = 0, .errors = 0 };
    state.context = AllocSetContextCreate(CurrentMemoryContext, "sachem index build", ALLOCSET_DEFAULT_SIZES);

    jobject volatile indexer = NULL;
    double volatile tuples = 0;

    PG_TRY();
    {
        indexer = indexer_init();
        state.indexer = indexer;

        indexer_begin(indexer, path, options.segments, options.bufferedDocs, options.bufferSize, true);

        tuples = table_index_build_scan(heap, index, indexInfo, true, true, build_callback, &state, NULL);

        indexer_set_marks(indexer, meta.generation, meta.token);
        indexer_commit(indexer, true);
        count_messages(index, indexer, &state.warnings, &state.errors);

        indexer_terminate(indexer);
    }
    PG_CATCH();
    {
        if(indexer != NULL)
        {
            indexer_rollback(indexer);
            indexer_terminate(indexer);
        }

        rmtree(path, true);

        PG_RE_THROW();
    }
    PG_END_TRY();

    MemoryContextDelete(state.context);

    /* the files are synchronized by the indexer, the entries of their directory and of those above it here */
    fsync_fname(get_database_path(), true);
    fsync_fname(psprintf("%s/sachem_indexes", DataDir), true);
    fsync_fname(DataDir, true);

    write_meta_page(index, &meta);

    report_messages(index, state.warnings, state.errors);

    IndexBuildResult *result = (IndexBuildResult *) palloc(sizeof(IndexBuildResult));
    result->heap_tuples = tuples;
    result->index_tuples = state.indexed;

    return result;
}


static void sachem_buildempty(Relation index)
{
    ereport(ERROR, (errcode(ERRCODE_FEATURE_NOT_SUPPORTED),
            errmsg("access method \"sachem\" does not support temporary and unlogged tables")));
}


/*
 * The batch of the rows that the current transaction has added to the table of an index and not yet written, if it
 * has one.
 *
 * A batch is that of an index as its relation is stored: an index that the transaction builds anew meanwhile (REINDEX,
 * TRUNCATE, a rewrite of its table) gets other files, which need none of the rows waiting for the previous ones, as
 * the build has taken those that the table still has. So the rows wait on in a batch of their own; should the build be
 * rolled back to a savepoint, the index has its previous files again, and the batch with them.
 */
static SachemBatch *find_batch(Relation index)
{
    for(SachemBatch *batch = batches; batch != NULL; batch = batch->next)
        if(batch->index == RelationGetRelid(index) && batch->storage == index->rd_locator.relNumber)
            return batch;

    return NULL;
}


static SachemBatch *create_batch(Relation index)
{
    SachemBatch *batch = (SachemBatch *) MemoryContextAllocZero(TopTransactionContext, sizeof(SachemBatch));

    batch->index = RelationGetRelid(index);
    batch->storage = index->rd_locator.relNumber;
    batch->context = AllocSetContextCreate(TopTransactionContext, "sachem index changes", ALLOCSET_DEFAULT_SIZES);
    batch->rows = (SachemRow *) MemoryContextAlloc(TopTransactionContext, BATCH_ROWS * sizeof(SachemRow));
    batch->next = batches;

    batches = batch;

    return batch;
}


static void clear_batch(SachemBatch *batch)
{
    batch->count = 0;
    batch->size = 0;

    MemoryContextReset(batch->context);
}


/*
 * A change of the files of an index, by one backend at a time, which the lock on the meta page sees to.
 *
 * The files bear the marks of their last commit, a generation and a token, and the meta page has the marks of the last
 * commit that it was told of. A change begins by checking that the files are those of the meta page, or one commit
 * ahead of it, as they are when a crash came between the commit and the note in the meta page: other files do not
 * belong to this state of the database. It ends by committing the files with new marks and noting these in the meta
 * page, which tells the backends that have the files open to take the changes over.
 *
 * Before the commit, the log of the database is flushed as far as this transaction has written it, which covers the
 * rows that the change adds: a document that outlived a crash while the row of its address did not would be found
 * for the row that gets the address later. It is flushed as well as far as the meta page was changed last, so the
 * files are never more than one commit ahead of what the meta page says after a crash.
 */
typedef struct
{
    Relation index;
    jobject indexer;
    SachemMetaPage meta;
    XLogRecPtr lsn;
    int64 generation;       /* of the files as the change has found them */
}
SachemChange;


static void abort_change(SachemChange *change)
{
    if(change->indexer != NULL)
    {
        jobject indexer = change->indexer;
        change->indexer = NULL;

        indexer_rollback(indexer);
        indexer_terminate(indexer);
    }
}


static void begin_change(SachemChange *change, Relation index)
{
    SachemOptions options = get_options(index);

    change->index = index;
    change->indexer = NULL;

    LockPage(index, META_BLOCK, ExclusiveLock);

    change->meta = read_meta_page(index, &change->lsn);

    char *path = get_directory_path(&change->meta);

    check_files(index, path);

    PG_TRY();
    {
        change->indexer = indexer_init();
        indexer_begin_changes(change->indexer, path, options.segments, options.bufferedDocs, options.bufferSize);

        int64 token;

        if(!indexer_get_marks(change->indexer, &change->generation, &token) ||
                !(change->generation == change->meta.generation ? token == change->meta.token :
                change->generation == change->meta.generation + 1))
            raise_foreign_files(index);
    }
    PG_CATCH();
    {
        abort_change(change);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


/*
 * Commits a change, and counts what the indexer has said about the molecules that the change has added and that were
 * not counted yet.
 */
static void commit_change(SachemChange *change, uint64 *warnings, uint64 *errors)
{
    XLogRecPtr flushed = Max(XactLastRecEnd, change->lsn);

    if(flushed != InvalidXLogRecPtr)
        XLogFlush(flushed);

    uint64 generation = change->generation + 1;
    uint64 token = new_number();

    indexer_set_marks(change->indexer, generation, token);
    indexer_commit_changes(change->indexer);
    count_messages(change->index, change->indexer, warnings, errors);

    jobject indexer = change->indexer;
    change->indexer = NULL;

    indexer_terminate(indexer);

    raise_generation(change->index, generation, token);

    UnlockPage(change->index, META_BLOCK, ExclusiveLock);
}


/*
 * Tells whether the row of an address is one that the current transaction has added, whatever became of it later.
 */
static bool is_own_row(Relation table, TupleTableSlot *slot, int64 key)
{
    ItemPointerData tid;
    bool isnull;

    key_to_tid(key, &tid);

    if(!table_tuple_fetch_row_version(table, &tid, SnapshotAny, slot))
        return false;

    Datum xmin = slot_getsysattr(slot, MinTransactionIdAttributeNumber, &isnull);

    return !isnull && TransactionIdIsCurrentTransactionId(DatumGetTransactionId(xmin));
}


/*
 * Writes the rows of a batch into the files of their index and commits the files. A transaction that is rolled back
 * afterwards leaves the documents of its rows in the files, where they are found and left out as the rows of any
 * rolled back transaction are, by what the table says about them.
 *
 * A row gets its document only if the table still has it as a row of this transaction. A row that the table has given
 * up while it waited here, like one that an INSERT ... ON CONFLICT added and took back, can be removed by a vacuum at
 * once, which finds no document of it to remove; a document written afterwards would stay for the row that gets the
 * address next.
 *
 * The validation of an index built concurrently (CREATE INDEX CONCURRENTLY, REINDEX CONCURRENTLY) adds the rows that
 * other transactions have committed while the index was built, which are rows of no transaction of the backend: they
 * get their documents as they are, as nothing removes them meanwhile. The validation adds only the rows that its
 * snapshot sees, and no vacuum of the table runs until the build ends.
 */
static void flush_batch(Relation index, SachemBatch *batch)
{
    if(batch->count == 0)
        return;

    uint64 warnings = 0;
    uint64 errors = 0;

    Relation table = table_open(index->rd_index->indrelid, AccessShareLock);
    TupleTableSlot *slot = table_slot_create(table, NULL);

    SachemChange change;
    begin_change(&change, index);

    PG_TRY();
    {
        for(int i = 0; i < batch->count; i++)
        {
            CHECK_FOR_INTERRUPTS();

            SachemRow *row = &batch->rows[i];

            if(unlikely(!row->validated && !is_own_row(table, slot, row->key)))
                continue;

            if(unlikely(indexer_add(change.indexer, row->key, row->id, row->molfile, row->length)))
                count_messages(index, change.indexer, &warnings, &errors);
        }

        commit_change(&change, &warnings, &errors);
    }
    PG_CATCH();
    {
        abort_change(&change);

        PG_RE_THROW();
    }
    PG_END_TRY();

    ExecDropSingleTupleTableSlot(slot);
    table_close(table, AccessShareLock);

    clear_batch(batch);
    report_messages(index, warnings, errors);
}


/*
 * Takes a row added to the table: its molecule is copied into the batch of the index, which is written when it is
 * large enough, before the transaction searches the index, and at the latest before the transaction commits. The end
 * of a statement does not write it: a transaction adding its rows by many statements would commit the files, which
 * takes a tenth of a second, for every one of them.
 */
static bool sachem_insert(Relation index, Datum *values, bool *isnull, ItemPointer tid, Relation heap,
        IndexUniqueCheck checkUnique, bool indexUnchanged, IndexInfo *indexInfo)
{
    /* a row without a molecule matches no query, so it has no document */
    if(isnull[0])
        return false;

    SachemBatch *batch = find_batch(index);

    if(batch == NULL)
        batch = create_batch(index);

    /* a full batch stays only when its write has failed and the error was caught, so the write is tried again */
    if(unlikely(batch->count == BATCH_ROWS))
        flush_batch(index, batch);

    struct varlena *molfile = PG_DETOAST_DATUM_PACKED(values[0]);

    SachemRow *row = &batch->rows[batch->count++];
    row->key = tid_to_key(tid);
    row->id = RelationGetDescr(index)->natts == 2 && !isnull[1] ? DatumGetInt32(values[1]) : INDEXER_NO_ID;
    row->subtransaction = GetCurrentSubTransactionId();
    row->validated = indexInfo != NULL && indexInfo->ii_Concurrent;
    row->length = VARSIZE_ANY_EXHDR(molfile);
    row->molfile = (char *) MemoryContextAlloc(batch->context, Max(row->length, 1));

    memcpy(row->molfile, VARDATA_ANY(molfile), row->length);
    batch->size += row->length;

    if((Pointer) molfile != DatumGetPointer(values[0]))
        pfree(molfile);

    if(batch->count == BATCH_ROWS || batch->size >= BATCH_SIZE)
        flush_batch(index, batch);

    return false;
}


/*
 * Before a transaction commits, or is prepared to, the rows that it has added and not yet written are written; the
 * batches themselves go with the memory of the transaction, however it ends.
 */
static void finish_transaction(XactEvent event, void *arg)
{
    if(event == XACT_EVENT_PRE_COMMIT || event == XACT_EVENT_PRE_PREPARE)
    {
        for(SachemBatch *batch = batches; batch != NULL; batch = batch->next)
        {
            if(batch->count == 0)
                continue;

            /* an index that the transaction has dropped or built anew meanwhile needs the rows no more */
            Relation index = try_index_open(batch->index, RowExclusiveLock);

            if(index != NULL)
            {
                if(index->rd_locator.relNumber == batch->storage)
                    flush_batch(index, batch);

                index_close(index, NoLock);
            }
        }
    }
    else if(event == XACT_EVENT_COMMIT || event == XACT_EVENT_ABORT || event == XACT_EVENT_PREPARE)
    {
        batches = NULL;
    }
}


/*
 * The rows added by a subtransaction that is rolled back are left out of the batches: they are dead, and writing them
 * could fail again for the reason that the subtransaction was rolled back for. A subtransaction has a greater
 * identifier than the one it runs in, so the rows of the subtransactions of the one rolled back go as well.
 */
static void finish_subtransaction(SubXactEvent event, SubTransactionId subtransaction, SubTransactionId parent, void *arg)
{
    if(event != SUBXACT_EVENT_ABORT_SUB)
        return;

    for(SachemBatch *batch = batches; batch != NULL; batch = batch->next)
    {
        int kept = 0;
        Size size = 0;

        for(int i = 0; i < batch->count; i++)
        {
            if(batch->rows[i].subtransaction < subtransaction)
            {
                size += batch->rows[i].length;
                batch->rows[kept++] = batch->rows[i];
            }
        }

        batch->count = kept;
        batch->size = size;
    }
}


/*
 * Removes the documents of the given addresses from the files of an index and commits the files. The removal has to
 * be committed before the vacuum goes on, which then lets the addresses be given to other rows.
 */
static void delete_keys(Relation index, const int64 *keys, int count)
{
    SachemChange change;
    begin_change(&change, index);

    PG_TRY();
    {
        /* a change that only removes documents has nothing said about it */
        uint64 warnings = 0;
        uint64 errors = 0;

        indexer_delete_keys(change.indexer, keys, count);
        commit_change(&change, &warnings, &errors);
    }
    PG_CATCH();
    {
        abort_change(&change);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


/*
 * Reads the addresses of all documents of an index, asks the callback about each, and removes the documents of the
 * addresses that the callback says to be dead. A vacuum of the table calls it with the dead rows that it has found,
 * and so does the validation of an index created concurrently, which only collects the addresses.
 *
 * The addresses are read from the files as they are now, without the lock that the changes of the files take: a
 * document added meanwhile is that of a new row, which is not dead. The lock is taken only to remove documents.
 */
static IndexBulkDeleteResult *sachem_bulkdelete(IndexVacuumInfo *info, IndexBulkDeleteResult *stats,
        IndexBulkDeleteCallback callback, void *callbackState)
{
    Relation index = info->index;

    if(stats == NULL)
        stats = (IndexBulkDeleteResult *) palloc0(sizeof(IndexBulkDeleteResult));

    SachemMetaPage meta = read_meta_page(index, NULL);
    char *path = get_directory_path(&meta);

    check_files(index, path);

    int64 *keys = (int64 *) palloc(VACUUM_KEYS * sizeof(int64));
    int64 *dead = (int64 *) palloc(VACUUM_DEAD_KEYS * sizeof(int64));
    int volatile deadCount = 0;
    double volatile kept = 0;
    double volatile removed = 0;

    jobject volatile reader = NULL;

    PG_TRY();
    {
        reader = key_reader_open(path);

        while(true)
        {
            #if PG_VERSION_NUM >= 180000
            vacuum_delay_point(false);
            #else
            vacuum_delay_point();
            #endif

            int count = key_reader_next(reader, keys, VACUUM_KEYS);

            if(count == 0)
                break;

            for(int i = 0; i < count; i++)
            {
                ItemPointerData tid;
                key_to_tid(keys[i], &tid);

                if(!callback(&tid, callbackState))
                {
                    kept++;
                    continue;
                }

                dead[deadCount++] = keys[i];
                removed++;

                if(deadCount == VACUUM_DEAD_KEYS)
                {
                    delete_keys(index, dead, deadCount);
                    deadCount = 0;
                }
            }
        }

        if(deadCount > 0)
            delete_keys(index, dead, deadCount);

        key_reader_close(reader, false);
    }
    PG_CATCH();
    {
        if(reader != NULL)
            key_reader_close(reader, true);

        PG_RE_THROW();
    }
    PG_END_TRY();

    pfree(keys);
    pfree(dead);

    stats->num_pages = RelationGetNumberOfBlocks(index);
    stats->num_index_tuples = kept;
    stats->tuples_removed += removed;
    stats->estimated_count = false;

    return stats;
}


/*
 * Removes the directories of the database that no index of the access method has. The database does not tell the
 * access method that an index was dropped, built anew or that its build was rolled back, so the directories that such
 * indexes leave behind are looked for when a table is vacuumed, which is always in a transaction of its own.
 *
 * A directory is in use when the meta page of an index names it, of an index as the committed catalog has it. An
 * index that another transaction is dropping or building anew is locked by it, and nothing is removed while the meta
 * page of some index cannot be read for that. A directory that no index has is that of an index being built for as
 * long as the transaction that has made it runs, and for the snapshot of the vacuum it runs when it had not ended
 * before the snapshot was taken: the catalog is read later than that, so an index created meanwhile is found there.
 */
static void remove_unused_directories(Relation current)
{
    if(!ActiveSnapshotSet())
        return;

    char *databasePath = get_database_path();
    DIR *dir = AllocateDir(databasePath);

    if(dir == NULL)
        return;

    List *names = NIL;
    struct dirent *entry;

    while((entry = ReadDirExtended(dir, databasePath, LOG)) != NULL)
    {
        uint64 directory;
        uint64 creator;
        int length = 0;

        if(sscanf(entry->d_name, "index-%16" SCNx64 "-%16" SCNx64 "%n", &directory, &creator, &length) == 2 &&
                entry->d_name[length] == '\0')
            names = lappend(names, pstrdup(entry->d_name));
    }

    FreeDir(dir);

    if(names == NIL)
        return;


    /* the indexes of the access method */
    List *indexes = NIL;
    Relation classes = table_open(RelationRelationId, AccessShareLock);
    SysScanDesc scan = systable_beginscan(classes, InvalidOid, false, NULL, 0, NULL);
    HeapTuple tuple;

    while(HeapTupleIsValid(tuple = systable_getnext(scan)))
    {
        Form_pg_class class = (Form_pg_class) GETSTRUCT(tuple);

        if(class->relkind == RELKIND_INDEX && class->relam == current->rd_rel->relam)
            indexes = lappend_oid(indexes, class->oid);
    }

    systable_endscan(scan);
    table_close(classes, AccessShareLock);


    /* the directories that the indexes have */
    List *used = NIL;
    ListCell *cell;

    foreach(cell, indexes)
    {
        Oid oid = lfirst_oid(cell);
        bool other = oid != RelationGetRelid(current);

        if(other && !ConditionalLockRelationOid(oid, AccessShareLock))
            return;

        Relation index = other ? try_relation_open(oid, NoLock) : current;

        if(index == NULL)
        {
            UnlockRelationOid(oid, AccessShareLock);
            continue;
        }

        SachemMetaPage meta;
        bool empty = RelationGetNumberOfBlocks(index) == 0;
        bool known = !empty && try_read_meta_page(index, &meta, NULL);

        if(known)
            used = lappend(used, get_directory_name(&meta));

        if(other)
            relation_close(index, AccessShareLock);

        if(!empty && !known)
            return;
    }


    /* the directories that no index has and that no running transaction has made */
    Snapshot snapshot = GetActiveSnapshot();
    uint64 next = U64FromFullTransactionId(ReadNextFullTransactionId());

    foreach(cell, names)
    {
        char *name = (char *) lfirst(cell);
        bool found = false;
        ListCell *item;

        foreach(item, used)
            if(strcmp(name, (char *) lfirst(item)) == 0)
                found = true;

        if(found)
            continue;

        uint64 directory;
        uint64 creator;

        if(sscanf(name, "index-%16" SCNx64 "-%16" SCNx64, &directory, &creator) != 2)
            continue;

        /* the status of a transaction is known only for those that are not too far in the past */
        bool running = creator >= next;

        if(!running && next - creator < (UINT64CONST(1) << 31))
            running = TransactionIdIsCurrentTransactionId((TransactionId) creator) ||
                    XidInMVCCSnapshot((TransactionId) creator, snapshot);

        if(running)
            continue;

        if(rmtree(psprintf("%s/%s", databasePath, name), true))
            ereport(LOG, (errmsg("removed the files \"%s\" of an index that exists no more", name)));
    }
}


/*
 * Removes the directories of the indexes of the databases that exist no more.
 */
static void remove_directories_of_dropped_databases(void)
{
    char *root = psprintf("%s/sachem_indexes", DataDir);
    DIR *dir = AllocateDir(root);

    if(dir == NULL)
        return;

    List *names = NIL;
    struct dirent *entry;

    while((entry = ReadDirExtended(dir, root, LOG)) != NULL)
    {
        size_t length = strspn(entry->d_name, "0123456789");

        if(length == 0 || length > 10 || entry->d_name[length] != '\0')
            continue;

        Oid database = (Oid) strtoul(entry->d_name, NULL, 10);

        if(database != MyDatabaseId && !SearchSysCacheExists1(DATABASEOID, ObjectIdGetDatum(database)))
            names = lappend(names, pstrdup(entry->d_name));
    }

    FreeDir(dir);

    ListCell *cell;

    foreach(cell, names)
        if(rmtree(psprintf("%s/%s", root, (char *) lfirst(cell)), true))
            ereport(LOG, (errmsg("removed the files of the indexes of the dropped database %s", (char *) lfirst(cell))));
}


/*
 * Nothing is left to do for the index itself after a vacuum. It is the occasion to remove the files that no index has
 * any more, which the log of the server tells about.
 */
static IndexBulkDeleteResult *sachem_vacuumcleanup(IndexVacuumInfo *info, IndexBulkDeleteResult *stats)
{
    if(!info->analyze_only)
    {
        remove_unused_directories(info->index);
        remove_directories_of_dropped_databases();
    }

    return stats;
}


/*
 * The cost of a scan as the planner estimates it for any index: the relation of the index has one page and the
 * selectivity is that of the operators. The operators themselves are declared expensive, so that a plan evaluating
 * one for every row of a table never looks better than a scan of the index.
 *
 * An index-only scan looks up the rows on the pages that are not visible to all by itself, before the executor looks
 * them up once more (check_hits), which is what it costs more than the planner counts for it: about the pages of those
 * rows read in their order and the rows on them. So a table with few such pages is scanned index-only, and a table
 * that was not vacuumed yet, where the rows would be looked up twice, by a plain scan.
 */
static void sachem_costestimate(PlannerInfo *root, IndexPath *path, double loopCount, Cost *indexStartupCost,
        Cost *indexTotalCost, Selectivity *indexSelectivity, double *indexCorrelation, double *indexPages)
{
    GenericCosts costs = { 0 };

    genericcostestimate(root, path, loopCount, &costs);

    if(path->path.pathtype == T_IndexOnlyScan)
    {
        RelOptInfo *rel = path->indexinfo->rel;

        costs.indexTotalCost += (1 - rel->allvisfrac) *
                (costs.indexSelectivity * rel->pages * seq_page_cost + costs.numIndexTuples * cpu_tuple_cost);
    }

    *indexStartupCost = costs.indexStartupCost;
    *indexTotalCost = costs.indexTotalCost;
    *indexSelectivity = costs.indexSelectivity;
    *indexCorrelation = costs.indexCorrelation;
    *indexPages = costs.numIndexPages;
}


/*
 * A scan can return the column that an index includes, the identifiers, which the documents of the rows keep. It
 * cannot return the molecules, as an index has them only as they are searched.
 */
static bool sachem_canreturn(Relation index, int attno)
{
    return attno > IndexRelationGetNumberOfKeyAttributes(index);
}


/*
 * Tells whether a scan of an index by the given path returns everything that the query uses of the table, so that
 * the table need not be read: the identifiers are returned, the molecules are not. The molecules are no loss when
 * nothing but the conditions that the scan serves uses them: the conditions on the table alone, and the conditions
 * joining it with the tables whose rows the scan takes as its parameters. A condition that the scan serves is served
 * exactly, so it is checked nowhere else.
 */
static bool returns_all(RelOptInfo *rel, IndexOptInfo *index, IndexPath *path)
{
    AttrNumber molecule = index->indexkeys[0];
    Relids outer = PATH_REQ_OUTER(&path->path);
    Bitmapset *used = NULL;
    List *served = NIL;
    ListCell *cell;

    foreach(cell, path->indexclauses)
        if(!lfirst_node(IndexClause, cell)->lossy)
            served = lappend(served, lfirst_node(IndexClause, cell)->rinfo);

    /*
     * The planner has the scan return the molecules whenever something above the scan uses them, which a condition
     * joining them with another table counts as, although a scan that takes the rows of that table as parameters
     * serves the condition by itself. So the molecules are not asked of the scan when nothing uses them but the table
     * itself and the tables of the parameters; which of their conditions the scan does not serve is found below. The
     * uses of the columns are not kept for the members of an inheritance tree, whose scans are left as they are.
     */
    bool unused = rel->reloptkind == RELOPT_BASEREL && molecule >= rel->min_attr && molecule <= rel->max_attr &&
            bms_is_subset(rel->attr_needed[molecule - rel->min_attr], bms_union(rel->relids, outer));

    foreach(cell, rel->reltarget->exprs)
    {
        Var *var = (Var *) lfirst(cell);

        if(unused && IsA(var, Var) && var->varno == rel->relid && var->varattno == molecule && var->varlevelsup == 0)
            continue;

        pull_varattnos((Node *) var, rel->relid, &used);
    }

    /* the conditions that the scan does not serve are checked for the rows it returns */
    foreach(cell, index->indrestrictinfo)
        if(!list_member_ptr(served, lfirst(cell)))
            pull_varattnos((Node *) lfirst_node(RestrictInfo, cell)->clause, rel->relid, &used);

    if(path->path.param_info != NULL)
        foreach(cell, path->path.param_info->ppi_clauses)
            if(!list_member_ptr(served, lfirst(cell)))
                pull_varattnos((Node *) lfirst_node(RestrictInfo, cell)->clause, rel->relid, &used);

    /* an index returns the column that it includes, and nothing else */
    int member = -1;

    while((member = bms_next_member(used, member)) >= 0)
        if(index->ncolumns != 2 || member + FirstLowInvalidHeapAttributeNumber != index->indexkeys[1])
            return false;

    return true;
}


/*
 * How many times a scan that takes the rows of other tables as its parameters is repeated, as the planner counts it
 * for the scans that it makes itself: as many times as the smallest of those tables has rows.
 */
static double get_loop_count(PlannerInfo *root, Relids outer)
{
    double count = 0;
    int member = -1;

    while((member = bms_next_member(outer, member)) >= 0)
    {
        RelOptInfo *other = member < root->simple_rel_array_size ? root->simple_rel_array[member] : NULL;

        if(other != NULL && !IS_DUMMY_REL(other) && other->rows > 0 && (count == 0 || other->rows < count))
            count = other->rows;
    }

    return count > 0 ? count : 1;
}


/*
 * The planner scans an index without reading the table, where the visibility map allows, only when the index returns
 * every column that the query uses of the table, among which it counts the columns of the conditions that the scan
 * itself serves: for the planner, an index that serves a condition on the molecules would have to return them. Such
 * a condition is served exactly, though, so nothing ever asks the scan for the molecules of the rows it returns. Hence
 * this hook, which the planner calls when it has made the paths of a table: every scan of an index that returns all
 * that the query needs (returns_all) gets a twin that does not read the table. The planner makes the plan of such a
 * scan only for an index that is declared to return the columns, so the index is declared so; the planner makes no
 * more scans of the index by itself after the hook. The twins return no molecule (a null).
 */
static void consider_index_only_scans(PlannerInfo *root, RelOptInfo *rel, Index rti, RangeTblEntry *rte)
{
    if(previousPathlistHook != NULL)
        previousPathlistHook(root, rel, rti, rte);

    if(rte->rtekind != RTE_RELATION || rte->inh || rte->tablesample != NULL || IS_DUMMY_REL(rel))
        return;

    #if PG_VERSION_NUM >= 190000
    if((rel->pgs_mask & PGS_CONSIDER_INDEXONLY) == 0)
        return;
    #else
    if(!enable_indexonlyscan)
        return;
    #endif

    ListCell *cell;

    foreach(cell, rel->indexlist)
    {
        IndexOptInfo *index = (IndexOptInfo *) lfirst(cell);

        if(index->amcostestimate != sachem_costestimate || index->hypothetical || index->indexkeys[0] == 0 ||
                index->canreturn[0])
            continue;

        /* the paths are collected first, as adding a path changes the list of the paths */
        List *paths = NIL;
        ListCell *item;

        foreach(item, rel->pathlist)
        {
            IndexPath *path = (IndexPath *) lfirst(item);

            if(IsA(path, IndexPath) && path->indexinfo == index && path->path.pathtype == T_IndexScan &&
                    path->indexorderbys == NIL && returns_all(rel, index, path))
                paths = lappend(paths, path);
        }

        if(paths == NIL)
            continue;

        index->canreturn[0] = true;

        foreach(item, paths)
        {
            IndexPath *path = (IndexPath *) lfirst(item);
            Relids outer = PATH_REQ_OUTER(&path->path);

            add_path(rel, (Path *) create_index_path(root, index, path->indexclauses, NIL, NIL, NIL,
                    ForwardScanDirection, true, outer, get_loop_count(root, outer), false));
        }
    }
}


static bool sachem_validate(Oid opclass)
{
    return true;
}


static IndexScanDesc sachem_beginscan(Relation index, int nkeys, int norderbys)
{
    IndexScanDesc scan = RelationGetIndexScan(index, nkeys, norderbys);

    SachemScan *state = (SachemScan *) palloc0(sizeof(SachemScan));
    state->owner = CurrentMemoryContext;
    state->context = AllocSetContextCreate(CurrentMemoryContext, "sachem index scan", ALLOCSET_DEFAULT_SIZES);
    state->map = InvalidBuffer;

    scan->xs_itupdesc = RelationGetDescr(index);
    scan->opaque = state;

    return scan;
}


static void sachem_rescan(IndexScanDesc scan, ScanKey keys, int nkeys, ScanKey orderbys, int norderbys)
{
    SachemScan *state = (SachemScan *) scan->opaque;

    MemoryContextReset(state->context);

    state->searched = false;
    state->count = 0;
    state->position = 0;
    state->keys = NULL;
    state->covered = 0;
    state->hits = NULL;
    state->checked = 0;
    state->seen = 0;
    state->changed = false;

    if(keys != NULL && scan->numberOfKeys > 0)
        memcpy(scan->keyData, keys, scan->numberOfKeys * sizeof(ScanKeyData));
}


static void sachem_endscan(IndexScanDesc scan)
{
    SachemScan *state = (SachemScan *) scan->opaque;

    if(state->map != InvalidBuffer)
        ReleaseBuffer(state->map);

    if(state->fetch != NULL)
        table_index_fetch_end(state->fetch);

    if(state->slot != NULL)
        ExecDropSingleTupleTableSlot(state->slot);

    if(state->tuple != NULL)
        pfree(state->tuple);

    if(state->empty != NULL)
        pfree(state->empty);

    MemoryContextDelete(state->context);
    pfree(state);
}


static Datum get_query_field(HeapTupleHeader query, AttrNumber number)
{
    bool isnull;
    Datum value = GetAttributeByNum(query, number, &isnull);

    if(unlikely(isnull))
        ereport(ERROR, (errcode(ERRCODE_NULL_VALUE_NOT_ALLOWED), errmsg("a field of a sachem query must not be null")));

    return value;
}


/*
 * Searches the index for one condition of a scan, whose argument is a query of the type of its operator. A search of
 * a substructure may be let only probe the index, for the given number of rows in a table of the given number of pages.
 */
static jobject search_key(jobject lucene, ScanKey key, SearchOutput output, int64 probe, int64 pages)
{
    HeapTupleHeader query = DatumGetHeapTupleHeader(key->sk_argument);

    if(key->sk_strategy == SUBSTRUCTURE_STRATEGY)
        return lucene_subsearch(lucene, DatumGetVarCharP(get_query_field(query, 1)), -1, false,
                DatumGetObjectId(get_query_field(query, 2)), DatumGetObjectId(get_query_field(query, 3)),
                DatumGetObjectId(get_query_field(query, 4)), DatumGetObjectId(get_query_field(query, 5)),
                DatumGetObjectId(get_query_field(query, 6)), DatumGetObjectId(get_query_field(query, 7)),
                DatumGetObjectId(get_query_field(query, 8)), DatumGetInt64(get_query_field(query, 9)), output, probe,
                pages);

    if(key->sk_strategy == SIMILARITY_STRATEGY)
    {
        float4 threshold = DatumGetFloat4(get_query_field(query, 2));
        int32 radius = DatumGetInt32(get_query_field(query, 3));

        check_similarity_arguments(threshold, radius);

        return lucene_simsearch(lucene, DatumGetVarCharP(get_query_field(query, 1)), -1, false, threshold, radius,
                DatumGetObjectId(get_query_field(query, 4)), DatumGetObjectId(get_query_field(query, 5)), output);
    }

    elog(ERROR, "%s: unknown strategy %d", __func__, key->sk_strategy);
}


/*
 * What a search of one condition of a scan is asked for besides the condition: the addresses from which on the rows are
 * wanted, as those below were found by a probe before, and what it may probe for itself (search_key). The search says
 * which addresses it has covered.
 */
typedef struct
{
    int64 from;
    int64 probe;
    int64 pages;
    int64 covered;
}
SachemPart;


/*
 * Searches the index for one condition of a scan and returns the addresses of the found rows.
 */
static int64 *search_keys(Relation index, jobject lucene, ScanKey key, SachemPart *part, uint64 *count)
{
    jobject volatile handler = NULL;
    int64 *keys = NULL;
    uint64 found = 0;

    PG_TRY();
    {
        handler = search_key(lucene, key, SEARCH_KEYS, part->probe, part->pages);
        keys = lucene_result_keys(handler, RelationGetRelationName(index), &found);
        part->covered = lucene_result_covered(handler);

        JavaDeleteRef(handler);
    }
    PG_CATCH();
    {
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    if(part->from > 0)
    {
        uint64 kept = 0;

        for(uint64 i = 0; i < found; i++)
            if(keys[i] >= part->from)
                keys[kept++] = keys[i];

        found = kept;
    }

    *count = found;

    return keys;
}


/*
 * Searches the index for one condition of an index-only scan and returns the found rows: their addresses with the
 * identifiers that the index keeps for them, when it keeps any.
 */
static SachemHit *search_hits(Relation index, jobject lucene, ScanKey key, SachemPart *part, uint64 *count)
{
    bool identifiers = RelationGetDescr(index)->natts == 2;
    jobject volatile handler = NULL;
    SachemHit *hits = NULL;
    uint64 found = 0;

    PG_TRY();
    {
        handler = search_key(lucene, key, identifiers ? SEARCH_ROWS : SEARCH_KEYS, part->probe, part->pages);
        part->covered = lucene_result_covered(handler);

        if(identifiers)
        {
            char *queryName;
            uint64 length;
            SearchRow *rows = lucene_result_rows(handler, &length, &queryName);

            hits = (SachemHit *) MemoryContextAllocHuge(CurrentMemoryContext, (Size) Max(length, 1) * sizeof(SachemHit));

            for(uint64 i = 0; i < length; i++)
            {
                if(rows[i].tid < part->from)
                    continue;

                /* a zero score marks a target whose matching exceeded the iteration limit */
                if(unlikely(rows[i].score == 0))
                {
                    CHECK_FOR_INTERRUPTS();

                    elog(NOTICE, "%s: isomorphism: iteration limit exceeded for the row (%u,%u) of index '%s'", queryName,
                            (uint32) (rows[i].tid >> 16), (uint32) (rows[i].tid & 0xffff), RelationGetRelationName(index));
                    continue;
                }

                hits[found++] = (SachemHit) { .key = rows[i].tid, .id = rows[i].id };
            }

            pfree(rows);
        }
        else
        {
            uint64 length;
            int64 *keys = lucene_result_keys(handler, RelationGetRelationName(index), &length);

            hits = (SachemHit *) MemoryContextAllocHuge(CurrentMemoryContext, (Size) Max(length, 1) * sizeof(SachemHit));

            for(uint64 i = 0; i < length; i++)
                if(keys[i] >= part->from)
                    hits[found++] = (SachemHit) { .key = keys[i], .id = INDEXER_NO_ID };

            pfree(keys);
        }

        JavaDeleteRef(handler);
    }
    PG_CATCH();
    {
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    *count = found;

    return hits;
}


/*
 * Orders the addresses and leaves out those that repeat; returns their number.
 */
static uint64 order_keys(int64 *keys, uint64 count)
{
    if(count == 0)
        return 0;

    sort_keys(keys, count);

    uint64 last = 0;

    for(uint64 i = 1; i < count; i++)
        if(keys[i] != keys[last])
            keys[++last] = keys[i];

    return last + 1;
}


/*
 * Keeps in the first of two ordered arrays the addresses that the second one has as well; returns their number.
 */
static uint64 intersect_keys(int64 *keys, uint64 count, const int64 *others, uint64 otherCount)
{
    uint64 kept = 0;
    uint64 j = 0;

    for(uint64 i = 0; i < count; i++)
    {
        while(j < otherCount && others[j] < keys[i])
            j++;

        if(j < otherCount && others[j] == keys[i])
            keys[kept++] = keys[i];
    }

    return kept;
}


/*
 * Orders the rows by their addresses and leaves out those whose address repeats; returns their number.
 */
static uint64 order_hits(SachemHit *hits, uint64 count)
{
    if(count == 0)
        return 0;

    sort_hits(hits, count);

    uint64 last = 0;

    for(uint64 i = 1; i < count; i++)
        if(hits[i].key != hits[last].key)
            hits[++last] = hits[i];

    return last + 1;
}


/*
 * Keeps in the first of two ordered arrays the rows whose addresses the second one has as well; returns their number.
 */
static uint64 intersect_hits(SachemHit *hits, uint64 count, const SachemHit *others, uint64 otherCount)
{
    uint64 kept = 0;
    uint64 j = 0;

    for(uint64 i = 0; i < count; i++)
    {
        while(j < otherCount && others[j].key < hits[i].key)
            j++;

        if(j < otherCount && others[j].key == hits[i].key)
            hits[kept++] = hits[i];
    }

    return kept;
}


/*
 * Gives the searcher of an index for a search by the given snapshot, with the files as they are now: at least as
 * the generation says that the meta page had before they were opened, which is returned when asked for.
 *
 * The files that the backend had open may hold the address of a row that was removed since, and that another row has
 * got: such a row is one that a snapshot of a query does not see, whereas other snapshots might.
 */
static jobject open_searcher(Relation index, Snapshot snapshot, uint64 *generation)
{
    if(unlikely(!IsMVCCSnapshot(snapshot)))
        elog(ERROR, "access method \"sachem\" supports only searches by the snapshots of queries");

    /* the rows that the transaction has added and not yet written have to be found as well */
    SachemBatch *batch = find_batch(index);

    if(batch != NULL)
        flush_batch(index, batch);

    SachemMetaPage meta = read_meta_page(index, NULL);
    SachemOptions options = get_options(index);
    char *path = get_directory_path(&meta);

    check_files(index, path);

    if(generation != NULL)
        *generation = meta.generation;

    jobject lucene = lucene_open(get_directory_name(&meta), path, options.threads, true, meta.generation);

    /*
     * The files are to be those that the meta page knows, or newer by what was committed since the page was read: the
     * marks of their commit lie between the generation read before they were opened and the one after that read now,
     * which the files have when a crash came before the meta page was told. Other files do not belong here.
     */
    PG_TRY();
    {
        int64 generation;
        int64 token;
        bool marked = lucene_commit_marks(lucene, &generation, &token);

        SachemMetaPage now = read_meta_page(index, NULL);

        if(!marked || generation < meta.generation || generation > now.generation + 1 ||
                (generation == meta.generation && token != meta.token) ||
                (generation == now.generation && token != now.token))
            raise_foreign_files(index);
    }
    PG_CATCH();
    {
        lucene_free(lucene);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return lucene;
}


/*
 * Runs the search of a scan. The whole result is taken over from the Java side at once, so that nothing the JVM holds
 * outlives the call, and it is returned in the order of the addresses, by which the rows lie in the table. A scan of
 * several conditions returns the rows that the searches of all of them find.
 *
 * Who reads a scan may be content with its first rows, like a query with a limit, which nothing tells the scan. So a
 * scan of a single substructure condition that is estimated to find many rows only probes the index at first: it
 * searches the rows at the start of the table. When those are returned and more are asked for, the index is searched
 * as a whole, which costs what it costs without the probe, and the rows that the probe has covered are left out.
 *
 * The rows of an index-only scan are returned with what the index keeps of them, and the executor looks a row up in
 * the table only when the visibility map does not say its page to be visible to all, so the scan itself has to know
 * that the query sees the rows it returns (check_hits). They are all seen when the whole table is visible to all and
 * the files have not changed since they were opened; the map is read whole for that when the rows are many enough.
 * Few rows of such a scan are looked up, if any, so they are returned as the index gives them, which is mostly in runs
 * of rising addresses: ordering them would cost more time than it spares.
 */
static void search(IndexScanDesc scan, SachemScan *state)
{
    Relation index = scan->indexRelation;
    SachemPart part = { .from = state->covered, .probe = 0, .pages = 0, .covered = PG_INT64_MAX };

    if(part.from == 0)
    {
        pgstat_count_index_scan(index);

        if(scan->numberOfKeys == 1 && scan->keyData[0].sk_strategy == SUBSTRUCTURE_STRATEGY && scan->heapRelation != NULL)
        {
            part.probe = PROBED_ROWS;
            part.pages = RelationGetNumberOfBlocks(scan->heapRelation);
        }
    }

    #if PG_VERSION_NUM >= 180000
    if(scan->instrument != NULL)
        scan->instrument->nsearches++;
    #endif

    MemoryContextReset(state->context);
    MemoryContext old = MemoryContextSwitchTo(state->context);

    int64 *keys = NULL;
    SachemHit *hits = NULL;
    uint64 count = 0;
    bool empty = false;

    for(int i = 0; i < scan->numberOfKeys; i++)
        if(scan->keyData[i].sk_flags & SK_ISNULL)
            empty = true;

    if(!empty)
    {
        jobject lucene = open_searcher(index, scan->xs_snapshot, &state->generation);

        PG_TRY();
        {
            for(int i = 0; i < scan->numberOfKeys; i++)
            {
                uint64 found;

                if(scan->xs_want_itup)
                {
                    SachemHit *result = search_hits(index, lucene, &scan->keyData[i], &part, &found);

                    /* the rows are ordered only to tell which of them all conditions have found */
                    if(scan->numberOfKeys > 1)
                        found = order_hits(result, found);

                    if(i == 0)
                    {
                        hits = result;
                        count = found;
                    }
                    else
                    {
                        count = intersect_hits(hits, count, result, found);
                        pfree(result);
                    }
                }
                else
                {
                    int64 *result = search_keys(index, lucene, &scan->keyData[i], &part, &found);

                    found = order_keys(result, found);

                    if(i == 0)
                    {
                        keys = result;
                        count = found;
                    }
                    else
                    {
                        count = intersect_keys(keys, count, result, found);
                        pfree(result);
                    }
                }
            }

            lucene_free(lucene);
        }
        PG_CATCH();
        {
            lucene_free(lucene);

            PG_RE_THROW();
        }
        PG_END_TRY();
    }

    MemoryContextSwitchTo(old);

    state->keys = keys;
    state->hits = hits;
    state->count = count;
    state->position = 0;
    state->covered = part.covered;
    state->checked = 0;
    state->seen = 0;
    state->changed = false;
    state->searched = true;

    if(hits != NULL && count / ROWS_PER_MAP_PAGE >= RelationGetNumberOfBlocks(scan->heapRelation) / (BLCKSZ * 4) + 1 &&
            is_all_visible(scan->heapRelation) && read_meta_page(index, NULL).generation == state->generation)
    {
        state->checked = count;
        state->seen = count;
    }
}


/*
 * Tells whether the query of a scan sees the row of an address, by looking the row up in the table.
 */
static bool is_seen(IndexScanDesc scan, SachemScan *state, int64 key)
{
    ItemPointerData tid;
    bool again = false;
    bool dead = false;

    key_to_tid(key, &tid);

    return table_index_fetch_tuple(state->fetch, &tid, scan->xs_snapshot, state->slot, &again, &dead);
}


/*
 * Checks the next rows of an index-only scan for being seen by its query and moves those that are seen behind the rows
 * that were found so before.
 *
 * A row on a page that the visibility map says to be visible to all is seen: the executor would take it so as well.
 * That holds only while the files are as the backend has them open, so the generation of the meta page is read after
 * the map; when it is another one than the files were opened for, the map vouches for nothing, now and for the rest of
 * the scan. Any other row is looked up in the table. The executor looks such a row up once more, unless a vacuum makes
 * its page visible to all meanwhile, which is why the scan cannot leave the rows to it: the executor would then take
 * the address of a row removed by that vacuum for a row that is seen. A row that the query sees is not removed while
 * the query runs, so what is found out here holds until the row is returned.
 */
static void check_hits(IndexScanDesc scan, SachemScan *state)
{
    enum { UNSEEN, SEEN, MAPPED } results[CHECKED_ROWS];

    Relation table = scan->heapRelation;
    uint64 start = state->checked;
    uint64 end = Min(start + CHECKED_ROWS, state->count);
    bool mapped = false;

    if(state->fetch == NULL)
    {
        MemoryContext old = MemoryContextSwitchTo(state->owner);

        state->slot = table_slot_create(table, NULL);

        #if PG_VERSION_NUM >= 190000
        state->fetch = table_index_fetch_begin(table, SO_NONE);
        #else
        state->fetch = table_index_fetch_begin(table);
        #endif

        MemoryContextSwitchTo(old);
    }

    BlockNumber page = InvalidBlockNumber;
    bool visible = false;

    for(uint64 i = start; i < end; i++)
    {
        /* the rows of a page mostly follow each other, so the map is asked once for them */
        if((BlockNumber) (state->hits[i].key >> 16) != page)
        {
            page = (BlockNumber) (state->hits[i].key >> 16);
            visible = !state->changed && VM_ALL_VISIBLE(table, page, &state->map);
        }

        if(visible)
        {
            results[i - start] = MAPPED;
            mapped = true;
        }
        else
        {
            results[i - start] = is_seen(scan, state, state->hits[i].key) ? SEEN : UNSEEN;
        }
    }

    if(mapped && read_meta_page(scan->indexRelation, NULL).generation != state->generation)
    {
        state->changed = true;

        for(uint64 i = start; i < end; i++)
            if(results[i - start] == MAPPED)
                results[i - start] = is_seen(scan, state, state->hits[i].key) ? SEEN : UNSEEN;
    }

    for(uint64 i = start; i < end; i++)
        if(results[i - start] != UNSEEN)
            state->hits[state->seen++] = state->hits[i];

    state->checked = end;

    /* no page of the table is kept from being cleaned up while the executor works on the rows */
    ExecClearTuple(state->slot);
    table_index_fetch_reset(state->fetch);
}


/*
 * Sets the columns of the index that an index-only scan returns for a row: the identifier, when the index keeps one
 * for the row, and never the molecule, which nothing asks for (consider_index_only_scans).
 */
static void set_columns(IndexScanDesc scan, SachemScan *state, int64 id)
{
    if(state->empty == NULL)
    {
        TupleDesc desc = RelationGetDescr(scan->indexRelation);
        MemoryContext old = MemoryContextSwitchTo(state->owner);

        state->empty = index_form_tuple(desc, (Datum[]) { (Datum) 0, (Datum) 0 }, (bool[]) { true, true });

        if(desc->natts == 2)
            state->tuple = index_form_tuple(desc, (Datum[]) { (Datum) 0, Int32GetDatum(0) }, (bool[]) { true, false });

        MemoryContextSwitchTo(old);
    }

    if(id == INDEXER_NO_ID || state->tuple == NULL)
    {
        scan->xs_itup = state->empty;
    }
    else
    {
        /* the identifier is the only value of the tuple, so it lies at the start of the data */
        *(int32 *) ((char *) state->tuple + IndexInfoFindDataOffset(state->tuple->t_info)) = (int32) id;

        scan->xs_itup = state->tuple;
    }
}


static bool sachem_gettuple(IndexScanDesc scan, ScanDirection direction)
{
    SachemScan *state = (SachemScan *) scan->opaque;

    /* the searches verify every molecule they return, so the rows need no recheck of the conditions */
    scan->xs_recheck = false;

    while(true)
    {
        if(!state->searched)
            search(scan, state);

        if(state->hits == NULL)
        {
            if(state->position < state->count)
            {
                key_to_tid(state->keys[state->position++], &scan->xs_heaptid);

                return true;
            }
        }
        else
        {
            while(state->position >= state->seen && state->checked < state->count)
                check_hits(scan, state);

            if(state->position < state->seen)
            {
                SachemHit *hit = &state->hits[state->position++];

                key_to_tid(hit->key, &scan->xs_heaptid);
                set_columns(scan, state, hit->id);

                return true;
            }
        }

        /* the rows that a probe has found are returned, so the index is searched for the others */
        if(state->covered == PG_INT64_MAX)
            return false;

        state->searched = false;
    }
}


/*
 * Opens the index of the access method that a name denotes, as the name can be written in a query: with a schema or
 * found by the search_path. Returns NULL when the name denotes no such index. The functions that read an index by its
 * name tell what its table holds, so their caller has to have the privilege to read the table. Asked to be quiet, it
 * returns NULL as well for an index that the caller may not read or that is not valid, instead of failing.
 */
static Relation try_open_named_index(VarChar *name, bool quiet)
{
    ErrorSaveContext context = { T_ErrorSaveContext };
    List *names = stringToQualifiedNameList(text_to_cstring(name), (Node *) &context);

    if(names == NIL || list_length(names) > 2)
        return NULL;

    Oid oid = RangeVarGetRelid(makeRangeVarFromNameList(names), AccessShareLock, true);

    if(!OidIsValid(oid))
        return NULL;

    Relation index = relation_open(oid, NoLock);

    if(index->rd_rel->relkind != RELKIND_INDEX || index->rd_indam->ambuild != sachem_build)
    {
        relation_close(index, AccessShareLock);
        return NULL;
    }

    Oid table = index->rd_index->indrelid;
    AclResult result = pg_class_aclcheck(table, GetUserId(), ACL_SELECT);

    if(quiet && (result != ACLCHECK_OK || !index->rd_index->indisvalid))
    {
        relation_close(index, AccessShareLock);
        return NULL;
    }

    if(result != ACLCHECK_OK)
        aclcheck_error(result, OBJECT_TABLE, get_rel_name(table));

    if(!index->rd_index->indisvalid)
        ereport(ERROR, (errcode(ERRCODE_OBJECT_NOT_IN_PREREQUISITE_STATE),
                errmsg("index \"%s\" is not valid", RelationGetRelationName(index))));

    return index;
}


static Relation open_named_index(VarChar *name)
{
    return try_open_named_index(name, false);
}


jobject sachem_index_searcher(VarChar *name)
{
    Relation index = open_named_index(name);

    if(index == NULL)
        return NULL;

    jobject lucene = open_searcher(index, GetActiveSnapshot(), NULL);

    relation_close(index, NoLock);

    return lucene;
}


char *sachem_index_path(VarChar *name)
{
    Relation index = open_named_index(name);

    if(index == NULL)
        return NULL;

    /* the rows that the transaction has added and not yet written are to be counted as well */
    SachemBatch *batch = find_batch(index);

    if(batch != NULL)
        flush_batch(index, batch);

    SachemMetaPage meta = read_meta_page(index, NULL);
    char *path = get_directory_path(&meta);

    check_files(index, path);
    relation_close(index, NoLock);

    return path;
}


/* a search of the searcher of an index, for the given number of the best rows or for all of them */
typedef jobject (*SearchCall)(jobject lucene, int32 topn, bool sort, SearchOutput output, void *arguments);


static SearchRow *call_search(jobject lucene, SearchCall call, void *arguments, int32 topn, bool sort, SearchOutput output,
        uint64 *count, char **queryName)
{
    jobject volatile handler = NULL;
    SearchRow *volatile rows = NULL;

    PG_TRY();
    {
        handler = call(lucene, topn, sort, output, arguments);
        rows = lucene_result_rows(handler, count, queryName);

        JavaDeleteRef(handler);
    }
    PG_CATCH();
    {
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return rows;
}


/*
 * Tells whether the visibility map says every page of a table to be visible to all. The map is read before the size of
 * the table: a page that the table gets in between is not counted then, which makes the answer "no", whereas the other
 * order could count the bit of such a page for that of an older one.
 */
static bool is_all_visible(Relation table)
{
    BlockNumber visible;

    visibilitymap_count(table, &visible, NULL);

    return visible == RelationGetNumberOfBlocks(table);
}


/*
 * Stores the rows of a search result that a search function returns: those that have an identifier, of which the rows
 * that the query does not see were deprived, up to the given number of them. Returns their number.
 */
static int32 store_rows(Tuplestorestate *store, TupleDesc desc, const SearchRow *rows, uint64 count, int32 topn)
{
    int32 stored = 0;

    for(uint64 i = 0; i < count && (topn < 0 || stored < topn); i++)
    {
        CHECK_FOR_INTERRUPTS();

        /* a zero score marks a target whose matching exceeded the iteration limit */
        if(rows[i].id == INDEXER_NO_ID || unlikely(rows[i].score == 0))
            continue;

        tuplestore_putvalues(store, desc, (Datum[]) { Int32GetDatum((int32) rows[i].id), Float4GetDatum(rows[i].score) },
                (bool[]) { false, false });

        stored++;
    }

    return stored;
}


/*
 * Reports the rows of a search result whose matching exceeded the iteration limit, by their identifiers, as the search
 * functions report them for the indexes of the configuration.
 */
static void report_unmatched_rows(Relation index, const char *queryName, const SearchRow *rows, uint64 count)
{
    for(uint64 i = 0; i < count; i++)
        if(unlikely(rows[i].score == 0) && rows[i].id != INDEXER_NO_ID)
            elog(NOTICE, "%s: isomorphism: iteration limit exceeded for target %i in index '%s'", queryName,
                    (int32) rows[i].id, RelationGetRelationName(index));
}


/*
 * The number of the rows of a search result that the index has ranked: all but those whose matching exceeded the
 * iteration limit, which a search for the best rows returns besides the number of rows that it was asked for.
 */
static int64 count_ranked_rows(const SearchRow *rows, uint64 count)
{
    int64 ranked = 0;

    for(uint64 i = 0; i < count; i++)
        if(likely(rows[i].score != 0))
            ranked++;

    return ranked;
}


/*
 * Searches an index for a search function from the index alone, without looking any row up in the table, which is
 * what the searches of the indexes of the configuration do. Returns false when that is not possible, having stored
 * nothing.
 *
 * It is possible when every page of the table is visible to all, by the visibility map: every row is then one that the
 * query sees, with the identifier that the index keeps for it. That is asked before the search, to know whether it is
 * worth trying, and it has to hold after it: the document of a row that the query does not see got into the files
 * after the row got into the table, which the map tells at once. It also holds only while the files are as the backend
 * has them open. A vacuum removes the documents of dead rows from the files, notes that in the meta page, and only
 * then lets the pages of the rows become visible to all, so a document of a dead row that the backend still has would
 * pass for a row to return. Hence the generation of the meta page is read once more after the map: when it is the one
 * that the files were opened for, no vacuum has got as far as the map meanwhile.
 */
static bool search_visible_table(Relation index, Relation table, jobject lucene, uint64 generation, Tuplestorestate *store,
        TupleDesc desc, bool sort, SearchCall call, void *arguments)
{
    if(!is_all_visible(table))
        return false;

    uint64 count;
    char *queryName;
    SearchRow *rows = call_search(lucene, call, arguments, -1, sort, SEARCH_IDENTIFIERS, &count, &queryName);

    if(!is_all_visible(table) || read_meta_page(index, NULL).generation != generation)
    {
        pfree(rows);
        return false;
    }

    pgstat_count_index_tuples(index, count);

    store_rows(store, desc, rows, count, -1);
    report_unmatched_rows(index, queryName, rows, count);
    pfree(rows);

    return true;
}


/*
 * Tells which rows of a search result the query sees, by looking them up in the table: a row that it sees gets the
 * identifier that the table has for it, and a row that it does not see is left without one. Given a buffer for the
 * visibility map, a row on a page that the map says to be visible to all is not looked up and keeps the identifier
 * that the index has for it. Returns whether there is such a row.
 */
static bool check_rows(Relation index, Relation table, IndexFetchTableData *fetch, TupleTableSlot *slot, Snapshot snapshot,
        AttrNumber column, SearchRow *rows, uint64 count, Buffer *map)
{
    BlockNumber page = InvalidBlockNumber;
    bool visible = false;
    bool mapped = false;

    for(uint64 i = 0; i < count; i++)
    {
        CHECK_FOR_INTERRUPTS();

        ItemPointerData tid;
        key_to_tid(rows[i].tid, &tid);

        /* the rows of a page mostly follow each other, so the map is asked once for them */
        if(ItemPointerGetBlockNumber(&tid) != page)
        {
            page = ItemPointerGetBlockNumber(&tid);
            visible = map != NULL && VM_ALL_VISIBLE(table, page, map);
        }

        if(visible)
        {
            mapped = true;
            continue;
        }

        bool again = false;
        bool dead = false;
        bool isnull = true;
        Datum id = (Datum) 0;

        if(table_index_fetch_tuple(fetch, &tid, snapshot, slot, &again, &dead))
        {
            pgstat_count_heap_fetch(index);

            id = slot_getattr(slot, column, &isnull);
        }

        rows[i].id = isnull ? INDEXER_NO_ID : DatumGetInt32(id);
    }

    return mapped;
}


/*
 * Searches an index for a search function, which returns the identifiers of the found rows with the scores: all of
 * them, in any order or ordered from the best one, or the given number of the best ones.
 *
 * The index has the documents of all versions of the rows, whereas the function returns the rows that the query sees.
 * All rows are asked for from the index alone when the whole table is visible to all (search_visible_table). Otherwise
 * the found rows are looked up in the table, which tells whether the snapshot of the query sees them, and their
 * identifiers are taken from there. For the best rows the index is so asked for more of them than are to be returned,
 * and for still more when too many of them turn out not to be seen. Rows of the same score are ordered by the
 * identifiers that the index keeps for them.
 *
 * A row on a page that the visibility map says to be visible to all is not looked up either: the identifier that the
 * index keeps for it is returned. As for the whole table, that holds only while the files are as the backend has them
 * open, so the generation of the meta page is read once more after the map was asked; when it is another one than the
 * files were opened for, the rows are looked up in the table after all.
 */
static void search_rows(Relation index, Tuplestorestate *store, TupleDesc desc, int32 topn, bool sort, SearchCall call,
        void *arguments)
{
    if(RelationGetDescr(index)->natts < 2)
        ereport(ERROR, (errcode(ERRCODE_OBJECT_NOT_IN_PREREQUISITE_STATE),
                errmsg("index \"%s\" does not include the identifiers of its rows", RelationGetRelationName(index)),
                errhint("The search functions return the values of the column that an index includes: "
                        "CREATE INDEX ... USING sachem (molecules) INCLUDE (identifiers).")));

    if(topn == 0)
        return;

    /* the statistics of the index count a search of a function as they count a scan */
    pgstat_count_index_scan(index);

    AttrNumber column = index->rd_index->indkey.values[1];
    Snapshot snapshot = GetActiveSnapshot();
    uint64 generation;
    jobject lucene = open_searcher(index, snapshot, &generation);

    Relation table = table_open(index->rd_index->indrelid, AccessShareLock);
    TupleTableSlot *slot = table_slot_create(table, NULL);
    Buffer map = InvalidBuffer;

    #if PG_VERSION_NUM >= 190000
    IndexFetchTableData *fetch = table_index_fetch_begin(table, SO_NONE);
    #else
    IndexFetchTableData *fetch = table_index_fetch_begin(table);
    #endif

    /* holds the rows of a search, and is emptied before the index is asked for more of them */
    MemoryContext context = AllocSetContextCreate(CurrentMemoryContext, "sachem index search", ALLOCSET_DEFAULT_SIZES);
    MemoryContext old = MemoryContextSwitchTo(context);

    PG_TRY();
    {
        if(topn > 0 || !search_visible_table(index, table, lucene, generation, store, desc, sort, call, arguments))
        {
            int64 limit = topn > 0 ? (int64) topn + Max(topn, 64) : -1;
            bool trust = true;

            while(true)
            {
                uint64 count;
                char *queryName;
                SearchRow *rows = call_search(lucene, call, arguments, (int32) Min(limit, INT_MAX), sort, SEARCH_ROWS,
                        &count, &queryName);

                /* the visibility map was to be trusted only if the files have not changed meanwhile */
                pgstat_count_index_tuples(index, count);

                if(trust && check_rows(index, table, fetch, slot, snapshot, column, rows, count, &map) &&
                        read_meta_page(index, NULL).generation != generation)
                    trust = false;

                if(!trust)
                    check_rows(index, table, fetch, slot, snapshot, column, rows, count, NULL);

                int32 stored = store_rows(store, desc, rows, count, topn);

                /* done with all rows, with enough of the best ones, or when the index has no more rows to give */
                if(topn < 0 || stored == topn || limit >= INT_MAX || count_ranked_rows(rows, count) < limit)
                {
                    report_unmatched_rows(index, queryName, rows, count);
                    break;
                }

                tuplestore_clear(store);
                MemoryContextReset(context);

                limit *= 4;
            }
        }
    }
    PG_FINALLY();
    {
        lucene_free(lucene);
    }
    PG_END_TRY();

    MemoryContextSwitchTo(old);
    MemoryContextDelete(context);

    if(map != InvalidBuffer)
        ReleaseBuffer(map);

    table_index_fetch_end(fetch);
    ExecDropSingleTupleTableSlot(slot);
    table_close(table, NoLock);
}


typedef struct
{
    VarChar *query;
    Oid search;
    Oid charge;
    Oid isotope;
    Oid radical;
    Oid stereo;
    Oid aromaticity;
    Oid tautomers;
    int64 matchingLimit;
}
SubstructureArguments;


typedef struct
{
    VarChar *query;
    float4 threshold;
    int32 radius;
    Oid aromaticity;
    Oid tautomers;
}
SimilarityArguments;


static jobject call_subsearch(jobject lucene, int32 topn, bool sort, SearchOutput output, void *arguments)
{
    SubstructureArguments *args = (SubstructureArguments *) arguments;

    return lucene_subsearch(lucene, args->query, topn, sort, args->search, args->charge, args->isotope, args->radical,
            args->stereo, args->aromaticity, args->tautomers, args->matchingLimit, output, 0, 0);
}


static jobject call_simsearch(jobject lucene, int32 topn, bool sort, SearchOutput output, void *arguments)
{
    SimilarityArguments *args = (SimilarityArguments *) arguments;

    return lucene_simsearch(lucene, args->query, topn, sort, args->threshold, args->radius, args->aromaticity,
            args->tautomers, output);
}


bool sachem_index_subsearch(VarChar *name, Tuplestorestate *store, TupleDesc desc, VarChar *query, int32 topn, bool sort,
        Oid search, Oid charge, Oid isotope, Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit)
{
    Relation index = open_named_index(name);

    if(index == NULL)
        return false;

    SubstructureArguments arguments = { query, search, charge, isotope, radical, stereo, aromaticity, tautomers, matchingLimit };

    search_rows(index, store, desc, topn, sort, call_subsearch, &arguments);
    relation_close(index, NoLock);

    return true;
}


bool sachem_index_simsearch(VarChar *name, Tuplestorestate *store, TupleDesc desc, VarChar *query, int32 topn, bool sort,
        float4 threshold, int32 radius, Oid aromaticity, Oid tautomers)
{
    Relation index = open_named_index(name);

    if(index == NULL)
        return false;

    SimilarityArguments arguments = { query, threshold, radius, aromaticity, tautomers };

    search_rows(index, store, desc, topn, sort, call_simsearch, &arguments);
    relation_close(index, NoLock);

    return true;
}


/*
 * index_messages(index) lists what the indexer has said about the molecules of the rows that an index of the access
 * method has and that the query sees: the warnings about indexed molecules and the reasons why the others are left out.
 * A row comes with its identifier, when the index includes the identifiers, and with its address in the table.
 */
PG_FUNCTION_INFO_V1(sachem_index_messages);
Datum sachem_index_messages(PG_FUNCTION_ARGS)
{
    VarChar *name = PG_GETARG_VARCHAR_P(0);

    TupleDesc desc;
    Tuplestorestate *store = init_result_store(fcinfo, &desc);

    Relation index = open_named_index(name);

    if(index == NULL)
        ereport(ERROR, (errcode(ERRCODE_UNDEFINED_OBJECT),
                errmsg("\"%s\" is not an index of access method \"sachem\"", text_to_cstring(name))));

    AttrNumber column = RelationGetDescr(index)->natts == 2 ? index->rd_index->indkey.values[1] : InvalidAttrNumber;
    Snapshot snapshot = GetActiveSnapshot();
    jobject lucene = open_searcher(index, snapshot, NULL);

    IndexMessage *messages;
    uint64 count;

    PG_TRY();
    {
        messages = lucene_messages(lucene, &count);
    }
    PG_FINALLY();
    {
        lucene_free(lucene);
    }
    PG_END_TRY();

    Relation table = table_open(index->rd_index->indrelid, AccessShareLock);
    TupleTableSlot *slot = table_slot_create(table, NULL);

    #if PG_VERSION_NUM >= 190000
    IndexFetchTableData *fetch = table_index_fetch_begin(table, SO_NONE);
    #else
    IndexFetchTableData *fetch = table_index_fetch_begin(table);
    #endif

    for(uint64 i = 0; i < count; i++)
    {
        CHECK_FOR_INTERRUPTS();

        ItemPointerData tid;
        key_to_tid(messages[i].tid, &tid);

        ItemPointerData address = tid;
        bool again = false;
        bool dead = false;

        if(!table_index_fetch_tuple(fetch, &tid, snapshot, slot, &again, &dead))
            continue;

        Datum values[3] = { (Datum) 0, ItemPointerGetDatum(&address), CStringGetTextDatum(messages[i].message) };
        bool nulls[3] = { true, false, false };

        if(column != InvalidAttrNumber)
            values[0] = slot_getattr(slot, column, &nulls[0]);

        tuplestore_putvalues(store, desc, values, nulls);
    }

    table_index_fetch_end(fetch);
    ExecDropSingleTupleTableSlot(slot);
    table_close(table, NoLock);
    relation_close(index, NoLock);

    return (Datum) 0;
}


/*
 * Estimates the number of the documents that a substructure query finds in an index, for the planner. Negative when it
 * cannot be told: nothing here fails for what a search of the index would report by itself, like missing files.
 *
 * The planner asks about a condition several times as it plans a query, so the last estimate is kept.
 */
static double estimate_substructure(Relation index, VarChar *query, Oid search, Oid charge, Oid isotope, Oid radical,
        Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit)
{
    static struct
    {
        Oid index;
        uint64 generation;
        Oid modes[7];
        int64 matchingLimit;
        Size length;
        char *query;
        double estimate;
    }
    last = { .index = InvalidOid };

    SachemBatch *batch = find_batch(index);
    SachemMetaPage meta;

    if((batch != NULL && batch->count > 0) || !try_read_meta_page(index, &meta, NULL))
        return -1;

    Oid modes[7] = { search, charge, isotope, radical, stereo, aromaticity, tautomers };
    Size length = VARSIZE(query) - VARHDRSZ;

    if(last.index == RelationGetRelid(index) && last.generation == meta.generation && last.matchingLimit == matchingLimit &&
            last.length == length && memcmp(last.modes, modes, sizeof(modes)) == 0 &&
            memcmp(last.query, VARDATA(query), length) == 0)
        return last.estimate;

    char *path = get_directory_path(&meta);

    if(!directory_exists(path))
        return -1;

    jobject lucene = lucene_open(get_directory_name(&meta), path, get_options(index).threads, true, meta.generation);
    double estimate;

    PG_TRY();
    {
        estimate = lucene_subestimate(lucene, query, search, charge, isotope, radical, stereo, aromaticity, tautomers,
                matchingLimit);
    }
    PG_FINALLY();
    {
        lucene_free(lucene);
    }
    PG_END_TRY();

    last.index = InvalidOid;

    if(last.query != NULL)
        pfree(last.query);

    last.query = (char *) MemoryContextAlloc(TopMemoryContext, Max(length, 1));
    memcpy(last.query, VARDATA(query), length);
    memcpy(last.modes, modes, sizeof(modes));

    last.length = length;
    last.matchingLimit = matchingLimit;
    last.generation = meta.generation;
    last.estimate = estimate;
    last.index = RelationGetRelid(index);

    return estimate;
}


/*
 * Estimates the number of the documents that a similarity query finds in an index, for the planner, as the number of
 * those that a substructure query finds is estimated; the index compares a sample of its molecules with the query.
 */
static double estimate_similarity(Relation index, VarChar *query, float4 threshold, int32 radius, Oid aromaticity,
        Oid tautomers)
{
    static struct
    {
        Oid index;
        uint64 generation;
        Oid modes[2];
        float4 threshold;
        int32 radius;
        Size length;
        char *query;
        double estimate;
    }
    last = { .index = InvalidOid };

    SachemBatch *batch = find_batch(index);
    SachemMetaPage meta;

    if((batch != NULL && batch->count > 0) || !try_read_meta_page(index, &meta, NULL))
        return -1;

    Oid modes[2] = { aromaticity, tautomers };
    Size length = VARSIZE(query) - VARHDRSZ;

    if(last.index == RelationGetRelid(index) && last.generation == meta.generation && last.threshold == threshold &&
            last.radius == radius && last.length == length && memcmp(last.modes, modes, sizeof(modes)) == 0 &&
            memcmp(last.query, VARDATA(query), length) == 0)
        return last.estimate;

    char *path = get_directory_path(&meta);

    if(!directory_exists(path))
        return -1;

    jobject lucene = lucene_open(get_directory_name(&meta), path, get_options(index).threads, true, meta.generation);
    double estimate;

    PG_TRY();
    {
        estimate = lucene_simestimate(lucene, query, threshold, radius, aromaticity, tautomers);
    }
    PG_FINALLY();
    {
        lucene_free(lucene);
    }
    PG_END_TRY();

    last.index = InvalidOid;

    if(last.query != NULL)
        pfree(last.query);

    last.query = (char *) MemoryContextAlloc(TopMemoryContext, Max(length, 1));
    memcpy(last.query, VARDATA(query), length);
    memcpy(last.modes, modes, sizeof(modes));

    last.length = length;
    last.threshold = threshold;
    last.radius = radius;
    last.generation = meta.generation;
    last.estimate = estimate;
    last.index = RelationGetRelid(index);

    return estimate;
}


/*
 * Finds an index of the access method on the given column of a table, as the planner has it for the table, by which
 * the conditions on the column are estimated; InvalidOid when there is none. Like the statistics of a column, the
 * estimates are for those who may read the table.
 */
static Oid find_estimating_index(PlannerInfo *root, Node *column, RelOptInfo **rel)
{
    if(IsA(column, RelabelType))
        column = (Node *) ((RelabelType *) column)->arg;

    if(root == NULL || !IsA(column, Var) || ((Var *) column)->varlevelsup != 0)
        return InvalidOid;

    Var *var = (Var *) column;

    if(var->varno <= 0 || var->varno >= root->simple_rel_array_size || root->simple_rel_array[var->varno] == NULL)
        return InvalidOid;

    *rel = root->simple_rel_array[var->varno];
    RangeTblEntry *entry = planner_rt_fetch(var->varno, root);

    if(entry->rtekind != RTE_RELATION || pg_class_aclcheck(entry->relid, GetUserId(), ACL_SELECT) != ACLCHECK_OK)
        return InvalidOid;

    ListCell *cell;

    foreach(cell, (*rel)->indexlist)
    {
        IndexOptInfo *info = (IndexOptInfo *) lfirst(cell);

        if(info->amcostestimate == sachem_costestimate && !info->hypothetical && info->indpred == NIL &&
                info->indexkeys[0] == var->varattno)
            return info->indexoid;
    }

    return InvalidOid;
}


/*
 * Estimates the fraction of the rows of a table that a substructure query on the given column finds, by an index of
 * the access method on that column. Negative when it cannot be told.
 */
static double estimate_selectivity(PlannerInfo *root, Node *column, VarChar *query, Oid search, Oid charge, Oid isotope,
        Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit)
{
    RelOptInfo *rel = NULL;
    Oid indexoid = find_estimating_index(root, column, &rel);

    if(!OidIsValid(indexoid))
        return -1;

    lucene_search_init();

    Relation index = index_open(indexoid, NoLock);
    double estimate = estimate_substructure(index, query, search, charge, isotope, radical, stereo, aromaticity,
            tautomers, matchingLimit);

    index_close(index, NoLock);

    if(estimate < 0)
        return -1;

    return Min(estimate / Max(Max(rel->tuples, estimate), 1), 1);
}


/*
 * Estimates the fraction of the rows of a table that a similarity query on the given column finds, by an index of the
 * access method on that column. Negative when it cannot be told.
 */
static double estimate_similarity_selectivity(PlannerInfo *root, Node *column, VarChar *query, float4 threshold,
        int32 radius, Oid aromaticity, Oid tautomers)
{
    RelOptInfo *rel = NULL;
    Oid indexoid = find_estimating_index(root, column, &rel);

    if(!OidIsValid(indexoid))
        return -1;

    lucene_search_init();

    Relation index = index_open(indexoid, NoLock);
    double estimate = estimate_similarity(index, query, threshold, radius, aromaticity, tautomers);

    index_close(index, NoLock);

    if(estimate < 0)
        return -1;

    return Min(estimate / Max(Max(rel->tuples, estimate), 1), 1);
}


/*
 * The selectivity of the substructure operator, which the planner asks for a condition "column @> query".
 */
PG_FUNCTION_INFO_V1(sachem_substructure_selectivity);
Datum sachem_substructure_selectivity(PG_FUNCTION_ARGS)
{
    PlannerInfo *root = (PlannerInfo *) PG_GETARG_POINTER(0);
    List *args = (List *) PG_GETARG_POINTER(2);
    double selectivity = -1;

    if(list_length(args) == 2 && IsA(lsecond(args), Const) && !((Const *) lsecond(args))->constisnull)
    {
        HeapTupleHeader query = DatumGetHeapTupleHeader(((Const *) lsecond(args))->constvalue);
        Datum values[9];
        bool known = true;

        for(int i = 0; i < 9; i++)
        {
            bool isnull;
            values[i] = GetAttributeByNum(query, i + 1, &isnull);

            if(isnull)
                known = false;
        }

        if(known)
            selectivity = estimate_selectivity(root, (Node *) linitial(args), DatumGetVarCharP(values[0]),
                    DatumGetObjectId(values[1]), DatumGetObjectId(values[2]), DatumGetObjectId(values[3]),
                    DatumGetObjectId(values[4]), DatumGetObjectId(values[5]), DatumGetObjectId(values[6]),
                    DatumGetObjectId(values[7]), DatumGetInt64(values[8]));
    }

    PG_RETURN_FLOAT8(selectivity >= 0 ? selectivity : PREDICATE_SELECTIVITY);
}


/*
 * The selectivity of the similarity operator, which the planner asks for a condition "column % query".
 */
PG_FUNCTION_INFO_V1(sachem_similarity_selectivity);
Datum sachem_similarity_selectivity(PG_FUNCTION_ARGS)
{
    PlannerInfo *root = (PlannerInfo *) PG_GETARG_POINTER(0);
    List *args = (List *) PG_GETARG_POINTER(2);
    double selectivity = -1;

    if(list_length(args) == 2 && IsA(lsecond(args), Const) && !((Const *) lsecond(args))->constisnull)
    {
        HeapTupleHeader query = DatumGetHeapTupleHeader(((Const *) lsecond(args))->constvalue);
        Datum values[5];
        bool known = true;

        for(int i = 0; i < 5; i++)
        {
            bool isnull;
            values[i] = GetAttributeByNum(query, i + 1, &isnull);

            if(isnull)
                known = false;
        }

        if(known)
            selectivity = estimate_similarity_selectivity(root, (Node *) linitial(args), DatumGetVarCharP(values[0]),
                    DatumGetFloat4(values[1]), DatumGetInt32(values[2]), DatumGetObjectId(values[3]),
                    DatumGetObjectId(values[4]));
    }

    PG_RETURN_FLOAT8(selectivity >= 0 ? selectivity : PREDICATE_SELECTIVITY);
}


/*
 * The planner support function of substructure_search and similarity_search: the number of the rows that a call
 * returns is estimated by the index, when the call names an index of the access method and its arguments are known
 * when it is planned. The planner takes a thousand rows for a call otherwise, whatever the query is.
 */
PG_FUNCTION_INFO_V1(sachem_search_support);
Datum sachem_search_support(PG_FUNCTION_ARGS)
{
    Node *request = (Node *) PG_GETARG_POINTER(0);

    if(!IsA(request, SupportRequestRows))
        PG_RETURN_POINTER(NULL);

    SupportRequestRows *rows = (SupportRequestRows *) request;

    if(!IsA(rows->node, FuncExpr))
        PG_RETURN_POINTER(NULL);

    /* a substructure search has twelve arguments, a similarity search eight */
    int size = list_length(((FuncExpr *) rows->node)->args);

    if(size != 12 && size != 8)
        PG_RETURN_POINTER(NULL);

    Datum values[12];
    ListCell *cell;
    int count = 0;

    foreach(cell, ((FuncExpr *) rows->node)->args)
    {
        Node *argument = (Node *) lfirst(cell);

        if(!IsA(argument, Const) || ((Const *) argument)->constisnull)
            PG_RETURN_POINTER(NULL);

        values[count++] = ((Const *) argument)->constvalue;
    }

    lucene_search_init();

    Relation index = try_open_named_index(DatumGetVarCharPP(values[0]), true);

    if(index == NULL)
        PG_RETURN_POINTER(NULL);

    double estimate;

    if(size == 12)
        estimate = estimate_substructure(index, DatumGetVarCharP(values[1]), DatumGetObjectId(values[2]),
                DatumGetObjectId(values[3]), DatumGetObjectId(values[4]), DatumGetObjectId(values[5]),
                DatumGetObjectId(values[6]), DatumGetObjectId(values[7]), DatumGetObjectId(values[8]),
                DatumGetInt64(values[11]));
    else
        estimate = estimate_similarity(index, DatumGetVarCharP(values[1]), DatumGetFloat4(values[2]),
                DatumGetInt32(values[3]), DatumGetObjectId(values[4]), DatumGetObjectId(values[5]));

    relation_close(index, NoLock);

    if(estimate < 0)
        PG_RETURN_POINTER(NULL);

    int32 topn = DatumGetInt32(values[size == 12 ? 9 : 6]);

    if(topn >= 0)
        estimate = Min(estimate, topn);

    rows->rows = Max(estimate, 1);

    PG_RETURN_POINTER(rows);
}


PG_FUNCTION_INFO_V1(sachem_index_handler);
Datum sachem_index_handler(PG_FUNCTION_ARGS)
{
    static const IndexAmRoutine routine =
    {
        .type = T_IndexAmRoutine,
        .amstrategies = 2,
        .amsupport = 0,
        .amoptsprocnum = 0,
        .amcanorder = false,
        .amcanorderbyop = false,
        .amcanbackward = false,
        .amcanunique = false,
        .amcanmulticol = false,
        .amoptionalkey = false,
        .amsearcharray = false,
        .amsearchnulls = false,
        .amstorage = false,
        .amclusterable = false,
        .ampredlocks = false,
        .amcanparallel = false,
        .amcanbuildparallel = false,
        .amcaninclude = true,
        .amusemaintenanceworkmem = false,
        .amsummarizing = false,
        .amparallelvacuumoptions = VACUUM_OPTION_NO_PARALLEL,
        .amkeytype = InvalidOid,

        .ambuild = sachem_build,
        .ambuildempty = sachem_buildempty,
        .aminsert = sachem_insert,
        .aminsertcleanup = NULL,
        .ambulkdelete = sachem_bulkdelete,
        .amvacuumcleanup = sachem_vacuumcleanup,
        .amcanreturn = sachem_canreturn,
        .amcostestimate = sachem_costestimate,
        .amoptions = sachem_options,
        .amproperty = NULL,
        .ambuildphasename = NULL,
        .amvalidate = sachem_validate,
        .amadjustmembers = NULL,
        .ambeginscan = sachem_beginscan,
        .amrescan = sachem_rescan,
        .amgettuple = sachem_gettuple,
        .amgetbitmap = NULL,
        .amendscan = sachem_endscan,
        .ammarkpos = NULL,
        .amrestrpos = NULL,
        .amestimateparallelscan = NULL,
        .aminitparallelscan = NULL,
        .amparallelrescan = NULL
    };

    /* since PostgreSQL 19, the routine is not copied and freed by the callers of the handler */
    #if PG_VERSION_NUM >= 190000
    PG_RETURN_POINTER(&routine);
    #else
    IndexAmRoutine *copy = makeNode(IndexAmRoutine);
    *copy = routine;

    PG_RETURN_POINTER(copy);
    #endif
}


/*
 * The functions of the operators and the predicates, which a scan of an index does not call: the scan passes the query
 * to the search of its index. They are asked for a single row where no index serves the condition, like a condition
 * that filters the rows found by another index, and they search the molecule of the row as an index holding just that
 * molecule would be searched, so they agree with the scans in everything: a molecule that cannot be indexed matches
 * nothing. Such a search converts the molecule as an index does when the row is added, which costs milliseconds.
 */
static bool match_substructure(struct varlena *molecule, VarChar *query, Oid search, Oid charge, Oid isotope, Oid radical,
        Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit)
{
    jobject volatile handler = NULL;
    bool volatile matched = false;

    PG_TRY();
    {
        handler = lucene_submatch(VARDATA_ANY(molecule), VARSIZE_ANY_EXHDR(molecule), query, search, charge, isotope,
                radical, stereo, aromaticity, tautomers, matchingLimit);

        matched = lucene_result_matched(handler);

        JavaDeleteRef(handler);
    }
    PG_CATCH();
    {
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return matched;
}


static bool match_similarity(struct varlena *molecule, VarChar *query, float4 threshold, int32 radius, Oid aromaticity,
        Oid tautomers)
{
    jobject volatile handler = NULL;
    bool volatile matched = false;

    PG_TRY();
    {
        handler = lucene_simmatch(VARDATA_ANY(molecule), VARSIZE_ANY_EXHDR(molecule), query, threshold, radius,
                aromaticity, tautomers);

        matched = lucene_result_matched(handler);

        JavaDeleteRef(handler);
    }
    PG_CATCH();
    {
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return matched;
}


PG_FUNCTION_INFO_V1(sachem_matches_substructure_query);
Datum sachem_matches_substructure_query(PG_FUNCTION_ARGS)
{
    struct varlena *molecule = PG_GETARG_VARLENA_PP(0);
    HeapTupleHeader query = PG_GETARG_HEAPTUPLEHEADER(1);

    PG_RETURN_BOOL(match_substructure(molecule, DatumGetVarCharP(get_query_field(query, 1)),
            DatumGetObjectId(get_query_field(query, 2)), DatumGetObjectId(get_query_field(query, 3)),
            DatumGetObjectId(get_query_field(query, 4)), DatumGetObjectId(get_query_field(query, 5)),
            DatumGetObjectId(get_query_field(query, 6)), DatumGetObjectId(get_query_field(query, 7)),
            DatumGetObjectId(get_query_field(query, 8)), DatumGetInt64(get_query_field(query, 9))));
}


PG_FUNCTION_INFO_V1(sachem_matches_similarity_query);
Datum sachem_matches_similarity_query(PG_FUNCTION_ARGS)
{
    struct varlena *molecule = PG_GETARG_VARLENA_PP(0);
    HeapTupleHeader query = PG_GETARG_HEAPTUPLEHEADER(1);

    PG_RETURN_BOOL(match_similarity(molecule, DatumGetVarCharP(get_query_field(query, 1)),
            DatumGetFloat4(get_query_field(query, 2)), DatumGetInt32(get_query_field(query, 3)),
            DatumGetObjectId(get_query_field(query, 4)), DatumGetObjectId(get_query_field(query, 5))));
}


PG_FUNCTION_INFO_V1(sachem_has_substructure);
Datum sachem_has_substructure(PG_FUNCTION_ARGS)
{
    PG_RETURN_BOOL(match_substructure(PG_GETARG_VARLENA_PP(0), PG_GETARG_VARCHAR_P(1), PG_GETARG_OID(2), PG_GETARG_OID(3),
            PG_GETARG_OID(4), PG_GETARG_OID(5), PG_GETARG_OID(6), PG_GETARG_OID(7), PG_GETARG_OID(8), PG_GETARG_INT64(9)));
}


PG_FUNCTION_INFO_V1(sachem_is_similar);
Datum sachem_is_similar(PG_FUNCTION_ARGS)
{
    PG_RETURN_BOOL(match_similarity(PG_GETARG_VARLENA_PP(0), PG_GETARG_VARCHAR_P(1), PG_GETARG_FLOAT4(2),
            PG_GETARG_INT32(3), PG_GETARG_OID(4), PG_GETARG_OID(5)));
}


/*
 * The planner support function of the predicates has_substructure and is_similar. It tells the planner that a call of
 * a predicate on an indexed column is the condition "column operator query" of the index, exactly, where the query is
 * what the function named as the type of the query makes of the arguments that follow the molecule: so a query needs
 * neither the operator, which has to be written with its schema, nor the query type. It also gives the calls the
 * selectivity that the operators have.
 */
PG_FUNCTION_INFO_V1(sachem_query_support);
Datum sachem_query_support(PG_FUNCTION_ARGS)
{
    Node *request = (Node *) PG_GETARG_POINTER(0);

    if(IsA(request, SupportRequestSelectivity))
    {
        SupportRequestSelectivity *selectivity = (SupportRequestSelectivity *) request;
        char *name = get_func_name(selectivity->funcid);
        double estimate = -1;

        /* a call of has_substructure on a column of a table, with the query and its arguments known */
        if(!selectivity->is_join && name != NULL && strcmp(name, "has_substructure") == 0 && list_length(selectivity->args) == 10)
        {
            Datum values[10];
            bool known = true;

            for(int i = 1; i < 10; i++)
            {
                Node *argument = (Node *) list_nth(selectivity->args, i);

                if(IsA(argument, Const) && !((Const *) argument)->constisnull)
                    values[i] = ((Const *) argument)->constvalue;
                else
                    known = false;
            }

            if(known)
                estimate = estimate_selectivity(selectivity->root, (Node *) linitial(selectivity->args),
                        DatumGetVarCharP(values[1]), DatumGetObjectId(values[2]), DatumGetObjectId(values[3]),
                        DatumGetObjectId(values[4]), DatumGetObjectId(values[5]), DatumGetObjectId(values[6]),
                        DatumGetObjectId(values[7]), DatumGetObjectId(values[8]), DatumGetInt64(values[9]));
        }

        /* a call of is_similar on a column of a table, with the query and its arguments known */
        if(!selectivity->is_join && name != NULL && strcmp(name, "is_similar") == 0 && list_length(selectivity->args) == 6)
        {
            Datum values[6];
            bool known = true;

            for(int i = 1; i < 6; i++)
            {
                Node *argument = (Node *) list_nth(selectivity->args, i);

                if(IsA(argument, Const) && !((Const *) argument)->constisnull)
                    values[i] = ((Const *) argument)->constvalue;
                else
                    known = false;
            }

            if(known)
                estimate = estimate_similarity_selectivity(selectivity->root, (Node *) linitial(selectivity->args),
                        DatumGetVarCharP(values[1]), DatumGetFloat4(values[2]), DatumGetInt32(values[3]),
                        DatumGetObjectId(values[4]), DatumGetObjectId(values[5]));
        }

        selectivity->selectivity = estimate >= 0 ? estimate : PREDICATE_SELECTIVITY;

        PG_RETURN_POINTER(request);
    }

    if(!IsA(request, SupportRequestIndexCondition))
        PG_RETURN_POINTER(NULL);

    SupportRequestIndexCondition *condition = (SupportRequestIndexCondition *) request;

    if(condition->indexarg != 0 || !IsA(condition->node, FuncExpr))
        PG_RETURN_POINTER(NULL);

    FuncExpr *call = (FuncExpr *) condition->node;
    Oid schema = get_func_namespace(condition->funcid);
    char *name = get_func_name(condition->funcid);
    char *queryName;
    StrategyNumber strategy;

    if(strcmp(name, "has_substructure") == 0)
    {
        queryName = "substructure_query";
        strategy = SUBSTRUCTURE_STRATEGY;
    }
    else if(strcmp(name, "is_similar") == 0)
    {
        queryName = "similarity_query";
        strategy = SIMILARITY_STRATEGY;
    }
    else
    {
        PG_RETURN_POINTER(NULL);
    }

    /* the operator of the strategy in the operator family of the index, which another access method does not have */
    Oid queryType = GetSysCacheOid2(TYPENAMENSP, Anum_pg_type_oid, CStringGetDatum(queryName), ObjectIdGetDatum(schema));
    Oid operator = OidIsValid(queryType) ? get_opfamily_member(condition->opfamily, TEXTOID, queryType, strategy) : InvalidOid;

    if(!OidIsValid(operator))
        PG_RETURN_POINTER(NULL);

    Oid *types;
    int count;

    get_func_signature(condition->funcid, &types, &count);

    if(unlikely(list_length(call->args) != count))
        PG_RETURN_POINTER(NULL);

    Oid constructor = LookupFuncName(list_make2(makeString(get_namespace_name(schema)), makeString(queryName)), count - 1,
            types + 1, false);

    Node *query = (Node *) makeFuncExpr(constructor, queryType, list_copy_tail(call->args, 1), InvalidOid, InvalidOid,
            COERCE_EXPLICIT_CALL);

    Expr *clause = make_opclause(operator, BOOLOID, false, (Expr *) linitial(call->args),
            (Expr *) eval_const_expressions(condition->root, query), InvalidOid, condition->indexcollation);

    condition->lossy = false;

    PG_RETURN_POINTER(list_make1(clause));
}
