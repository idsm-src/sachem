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
static jmethodID getMessagesMethod;
static jmethodID getCommitMarksMethod;
static jmethodID setCommitMarksMethod;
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

    beginChangesMethod = (*env)->GetMethodID(env, indexerClass, "beginChanges", "(Ljava/lang/String;IID)V");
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

    getCommitMarksMethod = (*env)->GetMethodID(env, indexerClass, "getCommitMarks", "()[J");
    java_check_exception(__func__);

    setCommitMarksMethod = (*env)->GetMethodID(env, indexerClass, "setCommitMarks", "(JJ)V");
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
