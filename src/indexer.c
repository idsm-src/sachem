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
static jmethodID commitIntoMethod;
static jmethodID maintainMethod;
static jmethodID addMethod;
static jmethodID deleteMethod;
static jmethodID deleteAllMethod;
static jmethodID commitMethod;
static jmethodID commitChangesMethod;
static jmethodID rollbackMethod;
static jmethodID getMessagesMethod;
static jfieldID messageKeyField;
static jfieldID messageTextField;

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

    beginChangesMethod = (*env)->GetMethodID(env, indexerClass, "beginChanges", "(JZIID)V");
    java_check_exception(__func__);

    commitIntoMethod = (*env)->GetMethodID(env, indexerClass, "commitInto", "(J)V");
    java_check_exception(__func__);

    maintainMethod = (*env)->GetMethodID(env, indexerClass, "maintain", "()Z");
    java_check_exception(__func__);

    commitChangesMethod = (*env)->GetMethodID(env, indexerClass, "commitChanges", "()V");
    java_check_exception(__func__);

    addMethod = (*env)->GetMethodID(env, indexerClass, "add", "(JJ[B)Z");
    java_check_exception(__func__);

    deleteMethod = (*env)->GetMethodID(env, indexerClass, "delete", "(J)V");
    java_check_exception(__func__);

    deleteAllMethod = (*env)->GetMethodID(env, indexerClass, "deleteAll", "([J)V");
    java_check_exception(__func__);

    commitMethod = (*env)->GetMethodID(env, indexerClass, "commit", "(Z)V");
    java_check_exception(__func__);

    rollbackMethod = (*env)->GetMethodID(env, indexerClass, "rollback", "()V");
    java_check_exception(__func__);

    getMessagesMethod = (*env)->GetMethodID(env, indexerClass, "getMessages", "()[Lcz/iocb/sachem/lucene/Indexer$Message;");
    java_check_exception(__func__);

    jclass messageClass = (*env)->FindClass(env, "cz/iocb/sachem/lucene/Indexer$Message");
    java_check_exception(__func__);

    messageKeyField = (*env)->GetFieldID(env, messageClass, "key", "J");
    java_check_exception(__func__);

    messageTextField = (*env)->GetFieldID(env, messageClass, "text", "Ljava/lang/String;");
    java_check_exception(__func__);

    JavaDeleteRef(messageClass);

    keyReaderClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "cz/iocb/sachem/lucene/KeyReader"));
    java_check_exception(__func__);

    keyReaderConstructor = (*env)->GetMethodID(env, keyReaderClass, "<init>", "(J)V");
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
static void indexer_open(jobject indexer, const char *path, int segments, int bufferedDocs, double bufferSize, bool tids)
{
    jstring volatile folder = NULL;

    PG_TRY();
    {
        folder = (*env)->NewStringUTF(env, path);
        java_check_exception(__func__);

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
    indexer_open(indexer, path, segments, bufferedDocs, bufferSize, tids);
}


/*
 * Opens an index of the access method, whose files are in the pages of the relation of the handle, for a batch of
 * changes of its rows, which indexer_commit_changes ends: the index is not merged into its segments at the end of a
 * batch, as indexer_commit merges it. The change may use again the pages that earlier changes have given back only
 * when it is told so (see PageDirectory of the Java side).
 */
void indexer_begin_changes(jobject indexer, jlong relation, bool reuse, int segments, int bufferedDocs, double bufferSize)
{
    (*env)->CallVoidMethod(env, indexer, beginChangesMethod, relation, (jboolean) reuse, segments, bufferedDocs,
            bufferSize);
    java_check_exception(__func__);
}


/*
 * Gives the molecule of a key to the indexer. An index of the access method keeps besides the identifier that the row
 * of the molecule has, unless it is INDEXER_NO_ID.
 *
 * The molecule is indexed by the threads of the indexer, so what the indexer says about it is known only later: the
 * function returns whether there are messages about the molecules given so far, which indexer_get_messages reads.
 */
bool indexer_add(jobject indexer, int64 key, int64 id, const char *molfile, size_t length)
{
    jbyteArray volatile molfileArray = NULL;
    bool volatile messages = false;

    PG_TRY();
    {
        molfileArray = (jbyteArray) (*env)->NewByteArray(env, length);
        java_check_exception(__func__);

        (*env)->SetByteArrayRegion(env, molfileArray, 0, length, (jbyte*) molfile);
        java_check_exception(__func__);

        messages = (*env)->CallBooleanMethod(env, indexer, addMethod, (jlong) key, (jlong) id, molfileArray);
        java_check_exception(__func__);

        JavaDeleteRef(molfileArray);
    }
    PG_CATCH();
    {
        JavaDeleteRef(molfileArray);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return messages;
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


void indexer_commit(jobject indexer, bool optimize)
{
    (*env)->CallVoidMethod(env, indexer, commitMethod, (jboolean) optimize);
    java_check_exception(__func__);
}


/*
 * Ends the build of a new index of the access method, which was built in a directory of the file system: its files
 * are copied into the pages of the relation of the handle and committed there.
 */
void indexer_commit_into(jobject indexer, jlong relation)
{
    (*env)->CallVoidMethod(env, indexer, commitIntoMethod, relation);
    java_check_exception(__func__);
}


/*
 * Maintains the pages of the relation of an index of the access method opened for changes: writes the segments that
 * keep the relation larger than its files need anew nearer to its start. Returns whether the changes are to be
 * committed.
 */
bool indexer_maintain(jobject indexer)
{
    bool maintained = (*env)->CallBooleanMethod(env, indexer, maintainMethod);
    java_check_exception(__func__);

    return maintained;
}


void indexer_commit_changes(jobject indexer)
{
    (*env)->CallVoidMethod(env, indexer, commitChangesMethod);
    java_check_exception(__func__);
}


/*
 * What the indexer has said about the molecules since the function was called last: a warning about a molecule that is
 * indexed all the same (it begins with "warning:"), or the reason why a molecule is left out. Everything is said once
 * the changes are committed. The array and the messages are allocated in the current memory context.
 */
IndexerMessage *indexer_get_messages(jobject indexer, int *count)
{
    jobjectArray volatile messages = NULL;
    jobject volatile message = NULL;
    jstring volatile text = NULL;
    IndexerMessage *volatile result = NULL;

    PG_TRY();
    {
        messages = (jobjectArray) (*env)->CallObjectMethod(env, indexer, getMessagesMethod);
        java_check_exception(__func__);

        jsize length = (*env)->GetArrayLength(env, messages);

        result = (IndexerMessage *) palloc(Max(length, 1) * sizeof(IndexerMessage));

        for(jsize i = 0; i < length; i++)
        {
            message = (*env)->GetObjectArrayElement(env, messages, i);
            java_check_exception(__func__);

            result[i].key = (*env)->GetLongField(env, message, messageKeyField);
            text = (jstring) (*env)->GetObjectField(env, message, messageTextField);

            const char *mstr = text != NULL ? (*env)->GetStringUTFChars(env, text, NULL) : NULL;
            result[i].message = pstrdup(mstr != NULL ? mstr : "unknown error");

            if(mstr != NULL)
                (*env)->ReleaseStringUTFChars(env, text, mstr);
            else
                (*env)->ExceptionClear(env);

            JavaDeleteRef(text);
            JavaDeleteRef(message);
        }

        *count = length;

        JavaDeleteRef(messages);
    }
    PG_CATCH();
    {
        JavaDeleteRef(messages);
        JavaDeleteRef(message);
        JavaDeleteRef(text);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return result;
}


void indexer_rollback(jobject indexer)
{
    (*env)->CallVoidMethod(env, indexer, rollbackMethod);
    java_check_exception(__func__);
}


/*
 * Opens a reader of the keys of all documents that the index of the access method in the pages of the relation of the
 * handle has now.
 */
jobject key_reader_open(jlong relation)
{
    indexer_java_init();

    jobject reader = (*env)->NewObject(env, keyReaderClass, keyReaderConstructor, relation);
    java_check_exception(__func__);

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
