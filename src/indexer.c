/*
 * The indexer of the Java side as the C code drives it: the functions below call the methods of an object of the class
 * Indexer, which writes the documents of molecules into the files of an index.
 */
#include <postgres.h>
#include <utils/builtins.h>
#include "indexer.h"
#include "java.h"
#include "sachem.h"


static bool initialized = false;
static jclass indexerClass;
static jmethodID constructor;
static jmethodID beginMethod;
static jmethodID beginChangesMethod;
static jmethodID addMethod;
static jmethodID deleteMethod;
static jmethodID deleteAllMethod;
static jmethodID commitMethod;
static jmethodID commitChangesMethod;
static jmethodID rollbackMethod;
static jmethodID getErrorsMethod;
static jmethodID getCommitMarksMethod;
static jmethodID setCommitMarksMethod;
static jfieldID errorIdField;
static jfieldID errorMessageField;

static jclass keyReaderClass;
static jmethodID keyReaderConstructor;
static jmethodID keyReaderNextMethod;
static jmethodID keyReaderCloseMethod;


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

    addMethod = (*env)->GetMethodID(env, indexerClass, "add", "(JJ[B)Ljava/lang/String;");
    java_check_exception(__func__);

    deleteMethod = (*env)->GetMethodID(env, indexerClass, "delete", "(J)V");
    java_check_exception(__func__);

    deleteAllMethod = (*env)->GetMethodID(env, indexerClass, "deleteAll", "([J)V");
    java_check_exception(__func__);

    commitMethod = (*env)->GetMethodID(env, indexerClass, "commit", "(Z)V");
    java_check_exception(__func__);

    rollbackMethod = (*env)->GetMethodID(env, indexerClass, "rollback", "()V");
    java_check_exception(__func__);

    getErrorsMethod = (*env)->GetMethodID(env, indexerClass, "getErrors", "()[Lcz/iocb/sachem/lucene/Indexer$IndexError;");
    java_check_exception(__func__);

    getCommitMarksMethod = (*env)->GetMethodID(env, indexerClass, "getCommitMarks", "()[J");
    java_check_exception(__func__);

    setCommitMarksMethod = (*env)->GetMethodID(env, indexerClass, "setCommitMarks", "(JJ)V");
    java_check_exception(__func__);

    jclass errorClass = (*env)->FindClass(env, "cz/iocb/sachem/lucene/Indexer$IndexError");
    java_check_exception(__func__);

    errorIdField = (*env)->GetFieldID(env, errorClass, "id", "J");
    java_check_exception(__func__);

    errorMessageField = (*env)->GetFieldID(env, errorClass, "message", "Ljava/lang/String;");
    java_check_exception(__func__);

    JavaDeleteRef(errorClass);

    keyReaderClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "cz/iocb/sachem/lucene/KeyReader"));
    java_check_exception(__func__);

    keyReaderConstructor = (*env)->GetMethodID(env, keyReaderClass, "<init>", "(Ljava/lang/String;)V");
    java_check_exception(__func__);

    keyReaderNextMethod = (*env)->GetMethodID(env, keyReaderClass, "next", "(I)[J");
    java_check_exception(__func__);

    keyReaderCloseMethod = (*env)->GetMethodID(env, keyReaderClass, "close", "()V");
    java_check_exception(__func__);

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
 * a molecule that is indexed all the same (it begins with "warning:"), or the reason why the molecule is left out. An
 * index of the access method keeps besides the identifier that the row of the molecule has, unless it is INDEXER_NO_ID.
 */
VarChar *indexer_add(jobject indexer, int64 key, int64 id, const char *molfile, size_t length)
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

        message = (jstring)(*env)->CallObjectMethod(env, indexer, addMethod, (jlong) key, (jlong) id, molfileArray);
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


/*
 * Removes the documents of the given keys from an index of the access method.
 */
void indexer_delete_keys(jobject indexer, const int64 *keys, int count)
{
    jlongArray volatile array = NULL;

    PG_TRY();
    {
        array = (*env)->NewLongArray(env, count);
        java_check_exception(__func__);

        (*env)->SetLongArrayRegion(env, array, 0, count, (const jlong *) keys);
        java_check_exception(__func__);

        (*env)->CallVoidMethod(env, indexer, deleteAllMethod, array);
        java_check_exception(__func__);

        JavaDeleteRef(array);
    }
    PG_CATCH();
    {
        JavaDeleteRef(array);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


/*
 * Reads the marks of the commit that an index of the access method was opened with: its generation and its token.
 * Returns false when the commit has no marks.
 */
bool indexer_get_marks(jobject indexer, int64 *generation, int64 *token)
{
    jlongArray marks = (jlongArray) (*env)->CallObjectMethod(env, indexer, getCommitMarksMethod);
    java_check_exception(__func__);

    if(marks == NULL)
        return false;

    jlong values[2];
    (*env)->GetLongArrayRegion(env, marks, 0, 2, values);
    java_check_exception(__func__);

    JavaDeleteRef(marks);

    *generation = values[0];
    *token = values[1];

    return true;
}


/*
 * Sets the marks that the next commit of the index gets.
 */
void indexer_set_marks(jobject indexer, int64 generation, int64 token)
{
    (*env)->CallVoidMethod(env, indexer, setCommitMarksMethod, (jlong) generation, (jlong) token);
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


/*
 * The molecules whose documents could not be created (by the threads creating the documents), with what the indexer
 * says about them; the array and the messages are allocated in the current memory context.
 */
IndexerError *indexer_get_errors(jobject indexer, int *count)
{
    jobjectArray volatile errors = NULL;
    jobject volatile error = NULL;
    jstring volatile message = NULL;
    IndexerError *volatile result = NULL;

    PG_TRY();
    {
        errors = (jobjectArray) (*env)->CallObjectMethod(env, indexer, getErrorsMethod);
        java_check_exception(__func__);

        jsize length = (*env)->GetArrayLength(env, errors);

        result = (IndexerError *) palloc(Max(length, 1) * sizeof(IndexerError));

        for(jsize i = 0; i < length; i++)
        {
            error = (*env)->GetObjectArrayElement(env, errors, i);
            java_check_exception(__func__);

            result[i].key = (*env)->GetLongField(env, error, errorIdField);
            message = (jstring) (*env)->GetObjectField(env, error, errorMessageField);

            const char *mstr = message != NULL ? (*env)->GetStringUTFChars(env, message, NULL) : NULL;
            result[i].message = pstrdup(mstr != NULL ? mstr : "unknown error");

            if(mstr != NULL)
                (*env)->ReleaseStringUTFChars(env, message, mstr);
            else
                (*env)->ExceptionClear(env);

            JavaDeleteRef(message);
            JavaDeleteRef(error);
        }

        *count = length;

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

    return result;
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


/*
 * Opens a reader of the keys of all documents that the index in the directory of the path has now.
 */
jobject key_reader_open(const char *path)
{
    indexer_java_init();

    jstring volatile folder = NULL;
    jobject volatile reader = NULL;

    PG_TRY();
    {
        folder = (*env)->NewStringUTF(env, path);
        java_check_exception(__func__);

        reader = (*env)->NewObject(env, keyReaderClass, keyReaderConstructor, folder);
        java_check_exception(__func__);

        JavaDeleteRef(folder);
    }
    PG_CATCH();
    {
        JavaDeleteRef(folder);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return reader;
}


/*
 * Reads the keys of the next documents into the given array, at most as many as the limit says, and returns their
 * number, which is zero at the end of the index.
 */
int key_reader_next(jobject reader, int64 *keys, int limit)
{
    jlongArray volatile array = NULL;
    int volatile count = 0;

    PG_TRY();
    {
        array = (jlongArray) (*env)->CallObjectMethod(env, reader, keyReaderNextMethod, (jint) limit);
        java_check_exception(__func__);

        count = (*env)->GetArrayLength(env, array);

        if(unlikely(count > limit))
            elog(ERROR, "%s: more keys than asked for", __func__);

        (*env)->GetLongArrayRegion(env, array, 0, count, (jlong *) keys);
        java_check_exception(__func__);

        JavaDeleteRef(array);
    }
    PG_CATCH();
    {
        JavaDeleteRef(array);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return count;
}


/*
 * Closes a reader of keys. A reader closed for an error that is being handled reports no failure of its own.
 */
void key_reader_close(jobject reader, bool failed)
{
    (*env)->CallVoidMethod(env, reader, keyReaderCloseMethod);

    if(failed)
        (*env)->ExceptionClear(env);
    else
        java_check_exception(__func__);

    JavaDeleteRef(reader);
}
