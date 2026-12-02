#include <postgres.h>
#include <catalog/pg_type.h>
#include <executor/spi.h>
#include <utils/builtins.h>
#include <utils/snapmgr.h>
#include <unistd.h>
#include <sys/types.h>
#include <dirent.h>
#include "indexer.h"
#include "java.h"
#include "sachem.h"


#define SYNC_FETCH_SIZE         100000


static bool initialized = false;
static jclass indexerClass;
static jmethodID constructor;
static jmethodID beginMethod;
static jmethodID beginChangesMethod;
static jmethodID addMethod;
static jmethodID deleteMethod;
static jmethodID commitMethod;
static jmethodID commitChangesMethod;
static jmethodID rollbackMethod;
static jmethodID getErrorsMethod;
static jfieldID errorIdField;
static jfieldID errorMessageField;


static void indexer_java_init()
{
    if(likely(initialized))
        return;

    java_init();


    indexerClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "cz/iocb/sachem/lucene/Indexer"));
    java_check_exception(__func__);

    constructor = (*env)->GetMethodID(env, indexerClass, "<init>", "()V");
    java_check_exception(__func__);

    beginMethod = (*env)->GetMethodID(env, indexerClass, "begin", "(Ljava/lang/String;IIDZ)V");
    java_check_exception(__func__);

    beginChangesMethod = (*env)->GetMethodID(env, indexerClass, "beginChanges", "(Ljava/lang/String;IID)V");
    java_check_exception(__func__);

    commitChangesMethod = (*env)->GetMethodID(env, indexerClass, "commitChanges", "()V");
    java_check_exception(__func__);

    addMethod = (*env)->GetMethodID(env, indexerClass, "add", "(J[B)Ljava/lang/String;");
    java_check_exception(__func__);

    deleteMethod = (*env)->GetMethodID(env, indexerClass, "delete", "(J)V");
    java_check_exception(__func__);

    commitMethod = (*env)->GetMethodID(env, indexerClass, "commit", "(Z)V");
    java_check_exception(__func__);

    rollbackMethod = (*env)->GetMethodID(env, indexerClass, "rollback", "()V");
    java_check_exception(__func__);

    getErrorsMethod = (*env)->GetMethodID(env, indexerClass, "getErrors", "()[Lcz/iocb/sachem/lucene/Indexer$IndexError;");
    java_check_exception(__func__);

    jclass errorClass = (*env)->FindClass(env, "cz/iocb/sachem/lucene/Indexer$IndexError");
    java_check_exception(__func__);

    errorIdField = (*env)->GetFieldID(env, errorClass, "id", "J");
    java_check_exception(__func__);

    errorMessageField = (*env)->GetFieldID(env, errorClass, "message", "Ljava/lang/String;");
    java_check_exception(__func__);

    JavaDeleteRef(errorClass);

    initialized = true;
}


jobject indexer_init(void)
{
    indexer_java_init();

    jobject indexer = (*env)->NewObject(env, indexerClass, constructor);
    java_check_exception(__func__);

    return indexer;
}


void indexer_terminate(jobject indexer)
{
    JavaDeleteRef(indexer);
}


/*
 * Opens the index in the directory of the path for changes. Its documents are keyed by the addresses of rows (tids)
 * in an index of the access method, and by the identifiers of compounds otherwise.
 */
static void indexer_open(jobject indexer, const char *path, int segments, int bufferedDocs, double bufferSize, bool tids,
        bool changes)
{
    jstring volatile folder = NULL;

    PG_TRY();
    {
        folder = (*env)->NewStringUTF(env, path);
        java_check_exception(__func__);

        if(changes)
            (*env)->CallVoidMethod(env, indexer, beginChangesMethod, folder, segments, bufferedDocs, bufferSize);
        else
            (*env)->CallVoidMethod(env, indexer, beginMethod, folder, segments, bufferedDocs, bufferSize, (jboolean) tids);

        java_check_exception(__func__);

        JavaDeleteRef(folder);
    }
    PG_CATCH();
    {
        JavaDeleteRef(folder);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


void indexer_begin(jobject indexer, const char *path, int segments, int bufferedDocs, double bufferSize, bool tids)
{
    indexer_open(indexer, path, segments, bufferedDocs, bufferSize, tids, false);
}


/*
 * Opens an index of the access method for a batch of changes of its rows, which indexer_commit_changes ends: the index
 * is not merged into its segments at the end of a batch, as indexer_commit merges it.
 */
void indexer_begin_changes(jobject indexer, const char *path, int segments, int bufferedDocs, double bufferSize)
{
    indexer_open(indexer, path, segments, bufferedDocs, bufferSize, true, true);
}


/*
 * Gives the molecule of a key to the indexer and returns what the indexer says about it, if anything: a warning about
 * a molecule that is indexed all the same (it begins with "warning:"), or the reason why the molecule is left out.
 */
VarChar *indexer_add(jobject indexer, int64 key, const char *molfile, size_t length)
{
    jbyteArray volatile molfileArray = NULL;
    jstring volatile message = NULL;
    VarChar *volatile result = NULL;

    PG_TRY();
    {
        molfileArray = (jbyteArray) (*env)->NewByteArray(env, length);
        java_check_exception(__func__);

        (*env)->SetByteArrayRegion(env, molfileArray, 0, length, (jbyte*) molfile);
        java_check_exception(__func__);

        message = (jstring)(*env)->CallObjectMethod(env, indexer, addMethod, (jlong) key, molfileArray);
        java_check_exception(__func__);

        if(unlikely(message != NULL))
        {
            jsize length = (*env)->GetStringUTFLength(env, message);

            result = (VarChar *) palloc(VARHDRSZ + length);
            SET_VARSIZE(result, VARHDRSZ + length);

            const char *mstr = (*env)->GetStringUTFChars(env, message, NULL);

            if(unlikely(mstr == NULL))
                elog(ERROR, "unknown jvm error");

            memcpy(VARDATA(result), mstr, length);

            (*env)->ReleaseStringUTFChars(env, message, mstr);
            JavaDeleteRef(message);
        }

        JavaDeleteRef(molfileArray);
    }
    PG_CATCH();
    {
        JavaDeleteRef(molfileArray);
        JavaDeleteRef(message);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return result;
}


void indexer_delete(jobject indexer, int64 key)
{
    (*env)->CallVoidMethod(env, indexer, deleteMethod, (jlong) key);
    java_check_exception(__func__);
}


void indexer_commit(jobject indexer, bool optimize)
{
    (*env)->CallVoidMethod(env, indexer, commitMethod, (jboolean) optimize);
    java_check_exception(__func__);
}


void indexer_commit_changes(jobject indexer)
{
    (*env)->CallVoidMethod(env, indexer, commitChangesMethod);
    java_check_exception(__func__);
}


static void indexer_report_error(Datum indexId, int32 id, const char *message)
{
    elog(NOTICE, "%i: %s", id, message);

    if(unlikely(SPI_execute_with_args("insert into sachem.compound_errors (index, compound, message) values ($1,$2,$3)", 3,
            (Oid[]) { INT4OID, INT4OID, TEXTOID }, (Datum[]) { indexId, Int32GetDatum(id), CStringGetTextDatum(message) },
            NULL, false, 0) != SPI_OK_INSERT))
        elog(ERROR, "%s: SPI_execute_with_args() failed", __func__);
}


/*
 * Reports the molecules whose documents could not be created (by the threads creating the documents), which are left
 * out of the index like those that cannot be parsed.
 */
static void indexer_report_errors(jobject indexer, Datum indexId)
{
    jobjectArray volatile errors = NULL;
    jobject volatile error = NULL;
    jstring volatile message = NULL;

    PG_TRY();
    {
        errors = (jobjectArray) (*env)->CallObjectMethod(env, indexer, getErrorsMethod);
        java_check_exception(__func__);

        jsize count = (*env)->GetArrayLength(env, errors);

        for(jsize i = 0; i < count; i++)
        {
            error = (*env)->GetObjectArrayElement(env, errors, i);
            java_check_exception(__func__);

            jlong id = (*env)->GetLongField(env, error, errorIdField);
            message = (jstring) (*env)->GetObjectField(env, error, errorMessageField);

            const char *mstr = message != NULL ? (*env)->GetStringUTFChars(env, message, NULL) : NULL;
            char *text = pstrdup(mstr != NULL ? mstr : "unknown error");

            if(mstr != NULL)
                (*env)->ReleaseStringUTFChars(env, message, mstr);
            else
                (*env)->ExceptionClear(env);

            JavaDeleteRef(message);
            JavaDeleteRef(error);

            indexer_report_error(indexId, (int32) id, text);
            pfree(text);
        }

        JavaDeleteRef(errors);
    }
    PG_CATCH();
    {
        JavaDeleteRef(errors);
        JavaDeleteRef(error);
        JavaDeleteRef(message);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


/*
 * The number of the molecules whose documents could not be created, which the indexer of an index of the access method
 * has noted in the index itself.
 */
int indexer_error_count(jobject indexer)
{
    jobjectArray errors = (jobjectArray) (*env)->CallObjectMethod(env, indexer, getErrorsMethod);
    java_check_exception(__func__);

    jsize count = (*env)->GetArrayLength(env, errors);
    JavaDeleteRef(errors);

    return count;
}


void indexer_rollback(jobject indexer)
{
    (*env)->CallVoidMethod(env, indexer, rollbackMethod);
    java_check_exception(__func__);
}


static void link_directory(const char *oldPath, const char *newPath)
{
    int volatile newdirfd = -1;
    int volatile olddirfd = -1;
    DIR *volatile dp = NULL;


    PG_TRY();
    {
        if(unlikely(mkdir(newPath, 0700) != 0))
            elog(ERROR, "%s: mkdir() failed", __func__);


        if(likely(oldPath != NULL))
        {
            if(unlikely((newdirfd = open(newPath, O_DIRECTORY)) == -1))
                elog(ERROR, "%s: open() failed", __func__);

            if(unlikely((olddirfd = open(oldPath, O_DIRECTORY)) == -1))
                elog(ERROR, "%s: open() failed", __func__);

            if(unlikely((dp = fdopendir(olddirfd)) == NULL))
                elog(ERROR, "%s: fdopendir() failed", __func__);


            struct dirent *ep;

            while((ep = readdir(dp)))
            {
                if(unlikely(ep->d_name[0] == '.'))
                    continue;

                if(unlikely(linkat(olddirfd, ep->d_name, newdirfd, ep->d_name, 0) != 0))
                    elog(ERROR, "%s: linkat() failed", __func__);
            }

            closedir(dp);
            dp = NULL;

            close(olddirfd);
            olddirfd = -1;

            close(newdirfd);
            newdirfd = -1;
        }
    }
    PG_CATCH();
    {
        if(dp != NULL)
            closedir(dp);

        if(olddirfd != -1)
            close(olddirfd);

        if(newdirfd != -1)
            close(newdirfd);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


static void delete_directory(int parent, const char *path)
{
    int volatile dirfd = -1;
    DIR *volatile dp = NULL;

    PG_TRY();
    {
        if(unlikely((dirfd = openat(parent, path, O_DIRECTORY)) == -1))
            elog(ERROR, "%s: openat() failed", __func__);

        if(unlikely((dp = fdopendir(dirfd)) == NULL))
            elog(ERROR, "%s: fdopendir() failed", __func__);


        struct dirent *ep;

        while((ep = readdir(dp)))
        {
            if(unlikely(ep->d_name[0] == '.'))
                continue;

            if(unlikely(unlinkat(dirfd, ep->d_name, 0) != 0))
                elog(ERROR, "%s: unlinkat() failed", __func__);
        }

        closedir(dp);
        dp = NULL;

        close(dirfd);
        dirfd = -1;

        if(unlikely(unlinkat(parent, path, AT_REMOVEDIR) != 0))
           elog(ERROR, "%s: unlinkat() failed", __func__);
    }
    PG_CATCH();
    {
        if(dp != NULL)
            closedir(dp);

        if(dirfd != -1)
            close(dirfd);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


/*
 * Removes the directory of a version of an index that a synchronization left without committing it (it was cancelled,
 * it failed or its transaction was rolled back), or that an earlier index of the same name left. No other
 * synchronization works in it, as each one locks the row of its index in the configuration.
 */
static void remove_stale_directory(const char *path)
{
    struct stat info;

    if(stat(path, &info) != 0)
    {
        if(likely(errno == ENOENT))
            return;

        elog(ERROR, "%s: stat() failed", __func__);
    }

    elog(NOTICE, "delete stale lucene index '%s'", strrchr(path, '/') + 1);
    delete_directory(AT_FDCWD, path);
}


PG_FUNCTION_INFO_V1(sync_data);
Datum sync_data(PG_FUNCTION_ARGS)
{
    VarChar *index = PG_GETARG_VARCHAR_P(0);
    bool verbose = PG_GETARG_BOOL(1);
    bool optimize = PG_GETARG_BOOL(2);

    /* the function declared by a script of an earlier version, which a database keeps until upgraded, has no such argument */
    bool rebuild = PG_NARGS() > 3 && PG_GETARG_BOOL(3);


    if(unlikely(SPI_connect() != SPI_OK_CONNECT))
        elog(ERROR, "%s: SPI_connect() failed", __func__);


    /*
     * load configuration, locked so that synchronizations and cleanups of the index run one after another; the lock
     * leaves the key of the row alone, as the audit rows refer to it: a lock for update would keep every change of a
     * compound by another transaction waiting until the synchronization ends
     */
    if(unlikely(SPI_execute_with_args("select id, version, quote_ident(schema_name), quote_ident(table_name), "
            "quote_ident(id_column), quote_ident(molfile_column), segments, buffered_docs, buffer_size, "
            "has_table_privilege($2, format('%I.%I', schema_name, table_name), 'SELECT') from "
            "sachem.configuration where index_name = $1 for no key update", 2,
            (Oid[]) { VARCHAROID, OIDOID }, (Datum[]) { PointerGetDatum(index), ObjectIdGetDatum(GetOuterUserId()) },
            NULL, false, 1) != SPI_OK_SELECT))
        elog(ERROR, "%s: SPI_execute_with_args() failed", __func__);

    if(unlikely(SPI_processed == 0))
        ereport(ERROR, (errcode(ERRCODE_UNDEFINED_OBJECT), errmsg("index \"%s\" does not exist", text_to_cstring(index))));

    if(unlikely(SPI_processed != 1 || SPI_tuptable == NULL || SPI_tuptable->tupdesc->natts != 10))
        elog(ERROR, "%s: SPI_execute_plan() failed", __func__);

    /*
     * The function reads the table with the privileges of its owner and tells what it finds: the compounds it cannot
     * read are quoted in its notices and in the log of errors. So the role calling it, the current one outside the
     * function, has to have the privilege to read the table.
     */
    if(unlikely(!DatumGetBool(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 10))))
        ereport(ERROR, (errcode(ERRCODE_INSUFFICIENT_PRIVILEGE), errmsg("permission denied for the table of index \"%s\"", text_to_cstring(index))));

    Datum indexId = SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 1);
    Datum version = SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 2);
    char *schemaName = text_to_cstring(DatumGetVarCharP(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 3)));
    char *tableName = text_to_cstring(DatumGetVarCharP(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 4)));
    char *idColumn = text_to_cstring(DatumGetVarCharP(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 5)));
    char *molfileColumn = text_to_cstring(DatumGetVarCharP(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 6)));
    int32 segments = DatumGetInt32(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 7));
    int32 bufferedDocs = DatumGetInt32(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 8));
    float8 bufferSize = DatumGetFloat4(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 9));
    char *indexName = text_to_cstring(index);


    /* clone old index */
    int oldIndexVersion = DatumGetInt32(version);
    int indexVersion = oldIndexVersion + 1;

    char *indexPath = get_index_path(indexName, indexVersion);

    /*
     * An index that has a version already is built anew, from all compounds of its table and without the files of
     * that version, when the caller asks for a rebuild, or when the files are missing: a database restored from a dump
     * keeps the configuration of its indexes but no files. A rebuilt index gets what only a new index does, like the
     * fields as the current version indexes them and the compounds an earlier version refused. The files of the
     * version it has are left as they are, so that version answers the searches until the transaction that builds the
     * new one commits, and cleanup removes it afterwards.
     */
    bool anew = false;

    if(oldIndexVersion != 0)
    {
        if(unlikely(!directory_exists(get_index_path(indexName, oldIndexVersion))))
        {
            elog(NOTICE, "the files of index '%s' are missing, it is built anew", indexName);
            anew = true;
        }
        else if(rebuild)
        {
            anew = true;
        }
    }

    if(unlikely(oldIndexVersion == 0 || anew))
        create_base_directory(indexName);

    remove_stale_directory(indexPath);

    if(likely(oldIndexVersion != 0 && !anew))
        link_directory(get_index_path(indexName, oldIndexVersion), indexPath);


    /* update version */
    if(unlikely(SPI_execute_with_args("update sachem.configuration set version = $2 where id = $1;", 2,
            (Oid[]) { INT4OID, INT4OID }, (Datum[]) { indexId, Int32GetDatum(indexVersion) }, NULL, false, 0) != SPI_OK_UPDATE))
        elog(ERROR, "%s: SPI_execute_with_args() failed", __func__);



    /*
     * The audit rows are read, and finally removed, under one snapshot, and only the versions of the rows it shows are
     * removed: a compound that a concurrent transaction adds or changes meanwhile leaves a new version of its audit row
     * (the audit triggers make one on every change), which stays for the next synchronization. Removing all rows of
     * the index at the end lost the changes committed while the compounds were converted.
     *
     * An index built anew reads its table under that snapshot instead, which holds every change the audit rows of the
     * snapshot stand for, so these are removed as well. Nothing is added to the audit rows for it: rows of all
     * compounds, not committed until the index is built, would keep every change of a compound by another transaction
     * waiting.
     */
    Snapshot snapshot = RegisterSnapshot(GetTransactionSnapshot());

    jobject indexer = indexer_init();

    PG_TRY();
    {
        indexer_begin(indexer, indexPath, segments, bufferedDocs, bufferSize, false);

        /* delete unnecessary data, of which an index built anew has none */
        if(likely(!anew))
        {
            PushActiveSnapshot(snapshot);
            Portal auditCursor = SPI_cursor_open_with_args(NULL,
                    "select id from sachem.compound_audit where delete and index = $1",
                    1, (Oid[]) { INT4OID }, (Datum[]) { indexId }, NULL, true, CURSOR_OPT_BINARY | CURSOR_OPT_NO_SCROLL);
            PopActiveSnapshot();

            while(true)
            {
                SPI_cursor_fetch(auditCursor, true, SYNC_FETCH_SIZE);

                if(unlikely(SPI_tuptable == NULL || SPI_tuptable->tupdesc->natts != 1))
                    elog(ERROR, "%s: SPI_cursor_fetch() failed", __func__);

                if(unlikely(SPI_processed == 0))
                    break;

                for(size_t i = 0; i < SPI_processed; i++)
                {
                    CHECK_FOR_INTERRUPTS();

                    indexer_delete(indexer, DatumGetInt32(SPI_get_value(SPI_tuptable->vals[i], SPI_tuptable->tupdesc, 1)));
                }
            }

            SPI_cursor_close(auditCursor);
        }


        /* convert new data: the audited compounds, or all compounds for an index built anew */
        char *query = anew ?
                psprintf("select cmp.%s, cmp.%s from %s.%s cmp where cmp.%s is not null",
                        idColumn, molfileColumn, schemaName, tableName, molfileColumn) :
                psprintf("select cmp.%s, cmp.%s from %s.%s cmp, sachem.compound_audit aud where cmp.%s = aud.id and cmp.%s is not null and aud.index = $1",
                        idColumn, molfileColumn, schemaName, tableName, idColumn, molfileColumn);

        PushActiveSnapshot(snapshot);
        Portal compoundCursor = SPI_cursor_open_with_args(NULL, query, anew ? 0 : 1, (Oid[]) { INT4OID },
                (Datum[]) { indexId }, NULL, true, CURSOR_OPT_BINARY | CURSOR_OPT_NO_SCROLL);
        PopActiveSnapshot();

        uint64 count = 0;

        while(true)
        {
            SPI_cursor_fetch(compoundCursor, true, SYNC_FETCH_SIZE);

            if(unlikely(SPI_tuptable == NULL || SPI_tuptable->tupdesc->natts != 2))
                elog(ERROR, "%s: SPI_cursor_fetch() failed", __func__);

            if(unlikely(SPI_processed == 0))
                break;

            uint64 processed = SPI_processed;
            SPITupleTable *tuptable = SPI_tuptable;

            for(int i = 0; i < processed; i++)
            {
                CHECK_FOR_INTERRUPTS();

                Datum id = SPI_get_value(tuptable->vals[i], tuptable->tupdesc, 1);
                Datum molfile = SPI_get_value(tuptable->vals[i], tuptable->tupdesc, 2);

                VarChar *data = DatumGetVarCharP(molfile);
                VarChar *message = indexer_add(indexer, DatumGetInt32(id), VARDATA(data), VARSIZE(data) - VARHDRSZ);

                if((Pointer) data != DatumGetPointer(molfile))
                    pfree(data);

                if(unlikely(message != NULL))
                {
                    char *notice = text_to_cstring(message);
                    indexer_report_error(indexId, DatumGetInt32(id), notice);
                    pfree(notice);
                    pfree(message);
                }
            }

            SPI_freetuptable(tuptable);

            count += processed;

            if(verbose)
                elog(NOTICE, "already processed: %lu", count);
        }

        SPI_cursor_close(compoundCursor);

        /* a version changed meanwhile fails the comparison of the row identifiers when the deletion rechecks it */
        SPIPlanPtr deletePlan = SPI_prepare("delete from sachem.compound_audit aud using "
                "(select ctid from sachem.compound_audit where index = $1) old where aud.ctid = old.ctid",
                1, (Oid[]) { INT4OID });

        if(unlikely(deletePlan == NULL))
            elog(ERROR, "%s: SPI_prepare() failed", __func__);

        if(unlikely(SPI_execute_snapshot(deletePlan, (Datum[]) { indexId }, NULL, snapshot, InvalidSnapshot, false, true,
                0) != SPI_OK_DELETE))
            elog(ERROR, "%s: SPI_execute_snapshot() failed", __func__);


        indexer_commit(indexer, optimize);
        indexer_report_errors(indexer, indexId);
    }
    PG_CATCH();
    {
        indexer_rollback(indexer);
        indexer_terminate(indexer);

        PG_RE_THROW();
    }
    PG_END_TRY();

    indexer_terminate(indexer);
    UnregisterSnapshot(snapshot);

    SPI_finish();
    PG_RETURN_VOID();
}


PG_FUNCTION_INFO_V1(cleanup);
Datum cleanup(PG_FUNCTION_ARGS)
{
    VarChar *index = PG_GETARG_VARCHAR_P(0);
    char *indexName = text_to_cstring(index);

    /*
     * The name is a part of the path of the files to remove, also when no index of the configuration bears it, like
     * the name of an index that was removed. So it has to be a name an index can have (the check of the configuration
     * table): another one, like "../<database>/<index>", would lead to the files of other indexes.
     */
    size_t length = strspn(indexName, "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_");

    if(unlikely(length == 0 || indexName[length] != '\0'))
        ereport(ERROR, (errcode(ERRCODE_INVALID_NAME), errmsg("invalid index name \"%s\"", indexName)));


    if(unlikely(SPI_connect() != SPI_OK_CONNECT))
        elog(ERROR, "%s: SPI_connect() failed", __func__);

    int version = 0;
    bool removed = true;

    /* locked, so that no synchronization of the index adds a version meanwhile (by the lock sync_data takes) */
    if(unlikely(SPI_execute_with_args("select version from sachem.configuration where index_name = $1 for no key update",
            1, (Oid[]) { VARCHAROID }, (Datum[]) { PointerGetDatum(index) }, NULL, false, 1) != SPI_OK_SELECT))
        elog(ERROR, "%s: SPI_execute_with_args() failed", __func__);

    if(likely(SPI_processed != 0))
    {
        if(unlikely(SPI_tuptable == NULL || SPI_tuptable->tupdesc->natts != 1))
            elog(ERROR, "%s: SPI_execute_plan() failed", __func__);

        version = DatumGetInt32(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 1));
        removed = false;
    }

    SPI_finish();


    char *luceneIndexName = get_index_name(version);
    int volatile dirfd = -1;
    DIR *volatile dp = NULL;

    if(unlikely((dirfd = open(get_base_path(indexName), O_DIRECTORY)) == -1 && errno != ENOENT))
        elog(ERROR, "%s: open() failed", __func__);

    if(dirfd == -1)
        PG_RETURN_VOID();


    PG_TRY();
    {
        if(unlikely((dp = fdopendir(dirfd)) == NULL))
            elog(ERROR, "%s: fdopendir() failed", __func__);


        struct dirent *ep;

        while((ep = readdir(dp)))
        {
            if(likely(is_index_name(ep->d_name)))
            {
                if(unlikely(strcmp(ep->d_name, luceneIndexName)))
                {
                    elog(NOTICE, "delete lucene index '%s'", ep->d_name);
                    delete_directory(dirfd, ep->d_name);
                }
            }
            else if(unlikely(strcmp(ep->d_name, ".") && strcmp(ep->d_name, "..")))
            {
                elog(WARNING, "unknown content '%s'", ep->d_name);
            }
        }

        closedir(dp);
        dp = NULL;

        close(dirfd);
        dirfd = -1;
    }
    PG_CATCH();
    {
        if(dp != NULL)
            closedir(dp);

        if(dirfd != -1)
            close(dirfd);

        PG_RE_THROW();
    }
    PG_END_TRY();

    /* the directory of a removed index goes as well, and so does that of the database once it is empty */
    if(removed)
    {
        if(rmdir(get_base_path(indexName)) != 0 && errno != ENOENT && errno != ENOTEMPTY && errno != EEXIST)
            elog(WARNING, "%s: rmdir() failed", __func__);
        else if(rmdir(get_database_path()) != 0 && errno != ENOENT && errno != ENOTEMPTY && errno != EEXIST)
            elog(WARNING, "%s: rmdir() failed", __func__);
    }

    PG_RETURN_VOID();
}
