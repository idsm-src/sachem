#include <postgres.h>
#include <catalog/pg_type.h>
#include <catalog/namespace.h>
#include <executor/spi.h>
#include <utils/memutils.h>
#include <utils/tuplestore.h>
#include <funcapi.h>
#include <math.h>
#include "enum.h"
#include "index.h"
#include "java.h"
#include "sachem.h"
#include "search.h"


static bool initialized = false;
static SPIPlanPtr configQueryPlan = NULL;

/* each table ends by an entry of InvalidOid, at which the conversion of a value stops */
static EnumValue searchModeTable[3 + 1];
static EnumValue chargeModeTable[3 + 1];
static EnumValue isotopeModeTable[3 + 1];
static EnumValue radicalModeTable[3 + 1];
static EnumValue stereoModeTable[2 + 1];
static EnumValue aromaticityModeTable[3 + 1];
static EnumValue tautomerModeTable[3 + 1];

typedef struct
{
    EnumValue *table;
    const char *type;
    const char *javaClass;
    const char *values[3];
    int count;
    int required;                       /* the values after so many may be missing in an older version of the extension */
}
EnumDefinition;

static const EnumDefinition enumDefinitions[] =
{
    { searchModeTable, "search_mode", "cz/iocb/sachem/molecule/SearchMode", { "SUBSTRUCTURE", "EXACT", "SMARTS" }, 3, 2 },
    { chargeModeTable, "charge_mode", "cz/iocb/sachem/molecule/ChargeMode", { "IGNORE", "DEFAULT_AS_UNCHARGED", "DEFAULT_AS_ANY" }, 3, 3 },
    { isotopeModeTable, "isotope_mode", "cz/iocb/sachem/molecule/IsotopeMode", { "IGNORE", "DEFAULT_AS_STANDARD", "DEFAULT_AS_ANY" }, 3, 3 },
    { radicalModeTable, "radical_mode", "cz/iocb/sachem/molecule/RadicalMode", { "IGNORE", "DEFAULT_AS_STANDARD", "DEFAULT_AS_ANY" }, 3, 3 },
    { stereoModeTable, "stereo_mode", "cz/iocb/sachem/molecule/StereoMode", { "IGNORE", "STRICT" }, 2, 2 },
    { aromaticityModeTable, "aromaticity_mode", "cz/iocb/sachem/molecule/AromaticityMode", { "PRESERVE", "DETECT", "AUTO" }, 3, 3 },
    { tautomerModeTable, "tautomer_mode", "cz/iocb/sachem/molecule/TautomerMode", { "IGNORE", "INCHI", "INCHI_ALL_HYDROGENS" }, 3, 2 }
};

/* the type search_mode of the extension whose enum values the OIDs in the tables are */
static Oid enumType = InvalidOid;

/* the greatest radius of the similarity fingerprints that an index keeps (Settings.maximumSimilarityDepth) */
static int32 maxSimilarityRadius;

static jclass searcherClass;
static jclass cdkExceptionClass;
static jclass inchiExceptionClass;
static jclass tautomerExceptionClass;
static jmethodID getMessageMethod;
static jmethodID getMethod;
static jmethodID getPagesMethod;
static jmethodID indexSizeMethod;
static jmethodID subsearchMethod;
static jmethodID simsearchMethod;
static jmethodID submatchMethod;
static jmethodID simmatchMethod;
static jmethodID subestimateMethod;
static jmethodID simestimateMethod;
static jmethodID similarityMethod;
static jmethodID messagesMethod;
static jfieldID messageTidsField;
static jfieldID messageTextsField;
static jfieldID nameField;
static jfieldID lengthField;
static jfieldID idsField;
static jfieldID tidsField;
static jfieldID scoresField;
static jfieldID coveredField;


static void load_enum_objects(void)
{
    for(int e = 0; e < lengthof(enumDefinitions); e++)
    {
        const EnumDefinition *definition = &enumDefinitions[e];

        jclass enumClass = (*env)->FindClass(env, definition->javaClass);
        java_check_exception(__func__);

        char *signature = psprintf("L%s;", definition->javaClass);

        for(int i = 0; i < definition->count; i++)
            definition->table[i].object = LookupJavaEnumValue(enumClass, definition->values[i], signature);

        JavaDeleteRef(enumClass);
    }
}


static Oid get_enum_type(void)
{
    return LookupExplicitEnumType(LookupExplicitNamespace("sachem", false), "search_mode");
}


static void load_enum_oids(void)
{
    Oid spaceid = LookupExplicitNamespace("sachem", false);

    for(int e = 0; e < lengthof(enumDefinitions); e++)
    {
        const EnumDefinition *definition = &enumDefinitions[e];
        Oid typoid = LookupExplicitEnumType(spaceid, definition->type);

        /* a value that the installed version of the extension does not have yet ends the table */
        for(int i = 0; i < definition->count; i++)
            definition->table[i].oid = i < definition->required ? LookupExplicitEnumValue(typoid, definition->values[i]) :
                    LookupOptionalEnumValue(typoid, definition->values[i]);
    }
}


/*
 * The object of a value of an enum type of the extension. The values are read again when one is not known: an update
 * of the extension in this session may have added it.
 */
static jobject convert_enum_value(EnumValue *table, Oid oid)
{
    for(int attempt = 0; attempt < 2; attempt++)
    {
        for(int i = 0; table[i].oid != InvalidOid; i++)
            if(table[i].oid == oid)
                return table[i].object;

        if(attempt == 0)
            load_enum_oids();
    }

    elog(ERROR, "unknown enum value %u", oid);
}


void lucene_search_init(void)
{
    if(likely(initialized))
    {
        /* the enum types and their values get new OIDs when the extension is created anew in the session */
        Oid typoid = get_enum_type();

        if(unlikely(typoid != enumType))
        {
            load_enum_oids();
            enumType = typoid;
        }

        return;
    }

    java_init();

    load_enum_objects();
    load_enum_oids();
    enumType = get_enum_type();


    /* prepare snapshot query plan */
    if(unlikely(configQueryPlan == NULL))
    {
        if(unlikely(SPI_connect() != SPI_OK_CONNECT))
            elog(ERROR, "%s: SPI_connect() failed", __func__);

        SPIPlanPtr plan = SPI_prepare(INDEX_CONFIG_QUERY, 1, (Oid[]) { VARCHAROID });

        if(unlikely(SPI_keepplan(plan) == SPI_ERROR_ARGUMENT))
            elog(ERROR, "%s: SPI_keepplan() failed", __func__);

        configQueryPlan = plan;

        SPI_finish();
    }


    /* java init */
    searcherClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "cz/iocb/sachem/lucene/Searcher"));
    java_check_exception(__func__);

    cdkExceptionClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "org/openscience/cdk/exception/CDKException"));
    java_check_exception(__func__);

    inchiExceptionClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "cz/iocb/sachem/molecule/InChITools$InChIException"));
    java_check_exception(__func__);

    tautomerExceptionClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "cz/iocb/sachem/molecule/InChITautomerGenerator$InChITautomerException"));
    java_check_exception(__func__);

    getMessageMethod = (*env)->GetMethodID(env, cdkExceptionClass, "getMessage", "()Ljava/lang/String;");
    java_check_exception(__func__);

    getMethod = (*env)->GetStaticMethodID(env, searcherClass, "get", "(Ljava/lang/String;Ljava/lang/String;IZJ)Lcz/iocb/sachem/lucene/Searcher;");
    java_check_exception(__func__);

    getPagesMethod = (*env)->GetStaticMethodID(env, searcherClass, "get", "(Ljava/lang/String;JIJ)Lcz/iocb/sachem/lucene/Searcher;");
    java_check_exception(__func__);

    indexSizeMethod = (*env)->GetMethodID(env, searcherClass, "indexSize", "()I");
    java_check_exception(__func__);

    subsearchMethod = (*env)->GetMethodID(env, searcherClass, "subsearch", "([BIZLcz/iocb/sachem/molecule/SearchMode;Lcz/iocb/sachem/molecule/ChargeMode;Lcz/iocb/sachem/molecule/IsotopeMode;Lcz/iocb/sachem/molecule/RadicalMode;Lcz/iocb/sachem/molecule/StereoMode;Lcz/iocb/sachem/molecule/AromaticityMode;Lcz/iocb/sachem/molecule/TautomerMode;JIJJ)Lcz/iocb/sachem/lucene/SearchResult;");
    java_check_exception(__func__);

    simsearchMethod = (*env)->GetMethodID(env, searcherClass, "simsearch", "([BIZFILcz/iocb/sachem/molecule/AromaticityMode;Lcz/iocb/sachem/molecule/TautomerMode;I)Lcz/iocb/sachem/lucene/SearchResult;");
    java_check_exception(__func__);

    submatchMethod = (*env)->GetStaticMethodID(env, searcherClass, "submatch", "([B[BLcz/iocb/sachem/molecule/SearchMode;Lcz/iocb/sachem/molecule/ChargeMode;Lcz/iocb/sachem/molecule/IsotopeMode;Lcz/iocb/sachem/molecule/RadicalMode;Lcz/iocb/sachem/molecule/StereoMode;Lcz/iocb/sachem/molecule/AromaticityMode;Lcz/iocb/sachem/molecule/TautomerMode;J)Lcz/iocb/sachem/lucene/SearchResult;");
    java_check_exception(__func__);

    simmatchMethod = (*env)->GetStaticMethodID(env, searcherClass, "simmatch", "([B[BFILcz/iocb/sachem/molecule/AromaticityMode;Lcz/iocb/sachem/molecule/TautomerMode;)Lcz/iocb/sachem/lucene/SearchResult;");
    java_check_exception(__func__);

    subestimateMethod = (*env)->GetMethodID(env, searcherClass, "subestimate", "([BLcz/iocb/sachem/molecule/SearchMode;Lcz/iocb/sachem/molecule/ChargeMode;Lcz/iocb/sachem/molecule/IsotopeMode;Lcz/iocb/sachem/molecule/RadicalMode;Lcz/iocb/sachem/molecule/StereoMode;Lcz/iocb/sachem/molecule/AromaticityMode;Lcz/iocb/sachem/molecule/TautomerMode;J)J");
    java_check_exception(__func__);

    simestimateMethod = (*env)->GetMethodID(env, searcherClass, "simestimate", "([BFILcz/iocb/sachem/molecule/AromaticityMode;Lcz/iocb/sachem/molecule/TautomerMode;)J");
    java_check_exception(__func__);

    similarityMethod = (*env)->GetStaticMethodID(env, searcherClass, "similarity", "([B[BILcz/iocb/sachem/molecule/AromaticityMode;)F");
    java_check_exception(__func__);

    messagesMethod = (*env)->GetMethodID(env, searcherClass, "messages", "()Lcz/iocb/sachem/lucene/Searcher$Messages;");
    java_check_exception(__func__);

    jclass messagesClass = (*env)->FindClass(env, "cz/iocb/sachem/lucene/Searcher$Messages");
    java_check_exception(__func__);

    messageTidsField = (*env)->GetFieldID(env, messagesClass, "tids", "[J");
    java_check_exception(__func__);

    messageTextsField = (*env)->GetFieldID(env, messagesClass, "messages", "[Ljava/lang/String;");
    java_check_exception(__func__);

    JavaDeleteRef(messagesClass);

    jclass settingsClass = (*env)->FindClass(env, "cz/iocb/sachem/lucene/Settings");
    java_check_exception(__func__);

    jfieldID maxSimilarityDepthField = (*env)->GetStaticFieldID(env, settingsClass, "maximumSimilarityDepth", "I");
    java_check_exception(__func__);

    maxSimilarityRadius = (*env)->GetStaticIntField(env, settingsClass, maxSimilarityDepthField);
    JavaDeleteRef(settingsClass);

    jclass resultClass = (*env)->FindClass(env, "cz/iocb/sachem/lucene/SearchResult");
    java_check_exception(__func__);

    nameField = (*env)->GetFieldID(env, resultClass, "name", "Ljava/lang/String;");
    java_check_exception(__func__);

    lengthField = (*env)->GetFieldID(env, resultClass, "length", "I");
    java_check_exception(__func__);

    idsField = (*env)->GetFieldID(env, resultClass, "ids", "[J");
    java_check_exception(__func__);

    tidsField = (*env)->GetFieldID(env, resultClass, "tids", "[J");
    java_check_exception(__func__);

    scoresField = (*env)->GetFieldID(env, resultClass, "scores", "[F");
    java_check_exception(__func__);

    coveredField = (*env)->GetFieldID(env, resultClass, "covered", "J");
    java_check_exception(__func__);


    initialized = true;
}


/*
 * Gives the searcher of the index in the directory of the path, which the Java side keeps under the name. The searches
 * of an index of the access method return the addresses of rows (tids), the others the identifiers of compounds. The
 * files of an index of the access method change in place: a searcher that was opened for another generation of them
 * takes the changes over.
 */
jobject lucene_open(const char *indexName, const char *path, int32 threads, bool tids, int64 generation)
{
    lucene_search_init();

    jstring volatile name = NULL;
    jstring volatile folder = NULL;
    jobject volatile instance = NULL;

    PG_TRY();
    {
        name = (*env)->NewStringUTF(env, indexName);
        java_check_exception(__func__);

        folder = (*env)->NewStringUTF(env, path);
        java_check_exception(__func__);

        instance = (*env)->CallStaticObjectMethod(env, searcherClass, getMethod, name, folder, threads, (jboolean) tids,
                (jlong) generation);
        java_check_exception(__func__);

        JavaDeleteRef(name);
        JavaDeleteRef(folder);
    }
    PG_CATCH();
    {
        JavaDeleteRef(name);
        JavaDeleteRef(folder);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return instance;
}


/*
 * Gives the searcher of an index of the access method, whose files are in the pages of the relation of the handle,
 * which the Java side keeps under the name. A searcher that was opened for another generation of the files takes the
 * changes over.
 */
jobject lucene_open_pages(const char *indexName, jlong relation, int32 threads, int64 generation)
{
    lucene_search_init();

    jstring volatile name = NULL;
    jobject volatile instance = NULL;

    PG_TRY();
    {
        name = (*env)->NewStringUTF(env, indexName);
        java_check_exception(__func__);

        instance = (*env)->CallStaticObjectMethod(env, searcherClass, getPagesMethod, name, relation, threads,
                (jlong) generation);
        java_check_exception(__func__);

        JavaDeleteRef(name);
    }
    PG_CATCH();
    {
        JavaDeleteRef(name);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return instance;
}


/*
 * The searcher of the index of the configuration that has the given name; NULL when there is none, as the name may be
 * that of an index of the access method.
 */
static jobject lucene_get(VarChar *index)
{
    lucene_search_init();

    IndexConfig config;

    if(!find_index_config(configQueryPlan, index, &config))
        return NULL;

    char *indexName = text_to_cstring(index);

    return lucene_open(indexName, get_index_path(indexName, config.version), config.threads, false, 0);
}


void lucene_free(jobject lucene)
{
    JavaDeleteRef(lucene);
}


int32 lucene_index_size(jobject lucene)
{
    int32 size = (*env)->CallIntMethod(env, lucene, indexSizeMethod);
    java_check_exception(__func__);
    return size;
}


/*
 * Takes the pending Java exception if it is an instance of the given class and returns its message; any other exception
 * stays pending. The exception is cleared before its message is asked for, as JNI allows no call while one is pending.
 */
static char *take_exception_message(jclass exceptionClass)
{
    jthrowable exception = (*env)->ExceptionOccurred(env);

    if(exception == NULL)
        return NULL;

    (*env)->ExceptionClear(env);

    if(!(*env)->IsInstanceOf(env, exception, exceptionClass))
    {
        (*env)->Throw(env, exception);
        JavaDeleteRef(exception);
        return NULL;
    }

    char *result = "unknown jvm error";
    jstring message = (jstring) (*env)->CallObjectMethod(env, exception, getMessageMethod);

    if((*env)->ExceptionCheck(env))
    {
        (*env)->ExceptionClear(env);
    }
    else if(message != NULL)
    {
        const char *mstr = (*env)->GetStringUTFChars(env, message, NULL);

        if(mstr != NULL)
        {
            result = pstrdup(mstr);
            (*env)->ReleaseStringUTFChars(env, message, mstr);
        }
        else
        {
            (*env)->ExceptionClear(env);
        }
    }

    JavaDeleteRef(message);
    JavaDeleteRef(exception);

    return result;
}


/*
 * The search functions return their results in a tuplestore filled by the call that searches, so that nothing the JVM
 * holds outlives the call: a function returning a row per call would hold the arrays of the results until its last
 * row, which an executor stopping early (LIMIT, an error) never asks for.
 */
Tuplestorestate *init_result_store(FunctionCallInfo fcinfo, TupleDesc *desc)
{
    ReturnSetInfo *rsinfo = (ReturnSetInfo *) fcinfo->resultinfo;

    if(rsinfo == NULL || !IsA(rsinfo, ReturnSetInfo) || !(rsinfo->allowedModes & SFRM_Materialize))
        ereport(ERROR, (errcode(ERRCODE_FEATURE_NOT_SUPPORTED),
                errmsg("set-valued function called in context that cannot accept a set")));

    MemoryContext oldcontext = MemoryContextSwitchTo(rsinfo->econtext->ecxt_per_query_memory);

    if(get_call_result_type(fcinfo, NULL, desc) != TYPEFUNC_COMPOSITE)
        elog(ERROR, "%s: return type must be a row type", __func__);

    Tuplestorestate *store = tuplestore_begin_heap(rsinfo->allowedModes & SFRM_Materialize_Random, false, work_mem);

    rsinfo->returnMode = SFRM_Materialize;
    rsinfo->setResult = store;
    rsinfo->setDesc = *desc;

    MemoryContextSwitchTo(oldcontext);

    return store;
}


/*
 * The name of the query of a search result as the notices about its targets present it.
 */
static char *get_query_name(jstring name)
{
    const char *mstr = name != NULL ? (*env)->GetStringUTFChars(env, name, NULL) : NULL;

    if(mstr == NULL)
    {
        (*env)->ExceptionClear(env);
        return "<unknown>";
    }

    char *queryName = mstr[0] == '\0' ? "<unnamed>" : psprintf("'%s'", mstr);
    (*env)->ReleaseStringUTFChars(env, name, mstr);

    return queryName;
}


static void store_search_result(Tuplestorestate *store, TupleDesc desc, VarChar *index, jobject handler)
{
    jstring volatile name = NULL;
    jlongArray volatile idsArray = NULL;
    jfloatArray volatile scoresArray = NULL;
    jlong *volatile ids = NULL;
    jfloat *volatile scores = NULL;

    PG_TRY();
    {
        name = (jstring) (*env)->GetObjectField(env, handler, nameField);
        idsArray = (jlongArray) (*env)->GetObjectField(env, handler, idsField);
        scoresArray = (jfloatArray) (*env)->GetObjectField(env, handler, scoresField);
        jint length = (*env)->GetIntField(env, handler, lengthField);
        java_check_exception(__func__);

        if(unlikely(length > (*env)->GetArrayLength(env, idsArray) || length > (*env)->GetArrayLength(env, scoresArray)))
            elog(ERROR, "%s: inconsistent search result", __func__);

        ids = (*env)->GetLongArrayElements(env, idsArray, NULL);
        scores = (*env)->GetFloatArrayElements(env, scoresArray, NULL);

        if(unlikely(ids == NULL || scores == NULL))
        {
            java_check_exception(__func__);
            elog(ERROR, "out of memory");
        }

        char *indexName = NULL;
        char *queryName = NULL;

        for(int i = 0; i < length; i++)
        {
            CHECK_FOR_INTERRUPTS();

            /* a zero score marks a target whose matching exceeded the iteration limit */
            if(scores[i] == 0)
            {
                if(queryName == NULL)
                {
                    indexName = text_to_cstring(index);
                    queryName = get_query_name(name);
                }

                elog(NOTICE, "%s: isomorphism: iteration limit exceeded for target %i in index '%s'", queryName, (int32) ids[i], indexName);
                continue;
            }

            Datum values[2] = { Int32GetDatum((int32) ids[i]), Float4GetDatum(scores[i]) };
            bool nulls[2] = { false, false };

            tuplestore_putvalues(store, desc, values, nulls);
        }

        JavaDeleteLongArray(idsArray, ids, JNI_ABORT);
        JavaDeleteFloatArray(scoresArray, scores, JNI_ABORT);
        JavaDeleteRef(name);
    }
    PG_CATCH();
    {
        JavaDeleteLongArray(idsArray, ids, JNI_ABORT);
        JavaDeleteFloatArray(scoresArray, scores, JNI_ABORT);
        JavaDeleteRef(name);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


/*
 * Copies the keys of the documents that a search has found into an array of the current memory context. A zero score
 * marks a target whose matching exceeded the iteration limit, which is reported and left out, as the search functions
 * do. The keys are those of an index of the access method, the addresses of rows.
 */
int64 *lucene_result_keys(jobject handler, const char *indexName, uint64 *count)
{
    jstring volatile name = NULL;
    jlongArray volatile idsArray = NULL;
    jfloatArray volatile scoresArray = NULL;
    jlong *volatile ids = NULL;
    jfloat *volatile scores = NULL;
    int64 *volatile keys = NULL;
    uint64 volatile found = 0;

    PG_TRY();
    {
        name = (jstring) (*env)->GetObjectField(env, handler, nameField);
        idsArray = (jlongArray) (*env)->GetObjectField(env, handler, idsField);
        scoresArray = (jfloatArray) (*env)->GetObjectField(env, handler, scoresField);
        jint length = (*env)->GetIntField(env, handler, lengthField);
        java_check_exception(__func__);

        if(unlikely(length > (*env)->GetArrayLength(env, idsArray) || length > (*env)->GetArrayLength(env, scoresArray)))
            elog(ERROR, "%s: inconsistent search result", __func__);

        ids = (*env)->GetLongArrayElements(env, idsArray, NULL);
        scores = (*env)->GetFloatArrayElements(env, scoresArray, NULL);

        if(unlikely(ids == NULL || scores == NULL))
        {
            java_check_exception(__func__);
            elog(ERROR, "out of memory");
        }

        keys = (int64 *) MemoryContextAllocHuge(CurrentMemoryContext, (Size) Max(length, 1) * sizeof(int64));
        char *queryName = NULL;

        for(int i = 0; i < length; i++)
        {
            if(unlikely(scores[i] == 0))
            {
                CHECK_FOR_INTERRUPTS();

                if(queryName == NULL)
                    queryName = get_query_name(name);

                elog(NOTICE, "%s: isomorphism: iteration limit exceeded for the row (%u,%u) of index '%s'", queryName,
                        (uint32) (ids[i] >> 16), (uint32) (ids[i] & 0xffff), indexName);
                continue;
            }

            keys[found++] = ids[i];
        }

        JavaDeleteLongArray(idsArray, ids, JNI_ABORT);
        JavaDeleteFloatArray(scoresArray, scores, JNI_ABORT);
        JavaDeleteRef(name);
    }
    PG_CATCH();
    {
        JavaDeleteLongArray(idsArray, ids, JNI_ABORT);
        JavaDeleteFloatArray(scoresArray, scores, JNI_ABORT);
        JavaDeleteRef(name);

        PG_RE_THROW();
    }
    PG_END_TRY();

    *count = found;

    return keys;
}


/*
 * Lists what the indexer has said about the molecules of the rows that an index of the access method has; the array
 * and the messages are allocated in the current memory context.
 */
IndexMessage *lucene_messages(jobject lucene, uint64 *count)
{
    jobject volatile result = NULL;
    jlongArray volatile tidsArray = NULL;
    jobjectArray volatile textsArray = NULL;
    jstring volatile text = NULL;
    IndexMessage *volatile messages = NULL;

    PG_TRY();
    {
        result = (*env)->CallObjectMethod(env, lucene, messagesMethod);
        java_check_exception(__func__);

        tidsArray = (jlongArray) (*env)->GetObjectField(env, result, messageTidsField);
        textsArray = (jobjectArray) (*env)->GetObjectField(env, result, messageTextsField);

        jsize length = (*env)->GetArrayLength(env, tidsArray);

        messages = (IndexMessage *) MemoryContextAllocHuge(CurrentMemoryContext, (Size) Max(length, 1) * sizeof(IndexMessage));

        for(jsize i = 0; i < length; i++)
        {
            jlong tid;
            (*env)->GetLongArrayRegion(env, tidsArray, i, 1, &tid);

            text = (jstring) (*env)->GetObjectArrayElement(env, textsArray, i);
            java_check_exception(__func__);

            const char *mstr = text != NULL ? (*env)->GetStringUTFChars(env, text, NULL) : NULL;

            messages[i].tid = tid;
            messages[i].message = pstrdup(mstr != NULL ? mstr : "unknown error");

            if(mstr != NULL)
                (*env)->ReleaseStringUTFChars(env, text, mstr);
            else
                (*env)->ExceptionClear(env);

            JavaDeleteRef(text);
        }

        *count = length;

        JavaDeleteRef(tidsArray);
        JavaDeleteRef(textsArray);
        JavaDeleteRef(result);
    }
    PG_CATCH();
    {
        JavaDeleteRef(text);
        JavaDeleteRef(tidsArray);
        JavaDeleteRef(textsArray);
        JavaDeleteRef(result);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return messages;
}


/*
 * Copies the rows that a search of an index of the access method has found, asked for the identifiers or for rows, into
 * an array of the current memory context, in the order of the result. A row has the identifier that the index keeps for
 * it (PG_INT64_MIN when it keeps none), its address, when the search was asked for the addresses, and the score, which
 * is zero for a target whose matching exceeded the iteration limit. The name of the query is given as the notices
 * about such targets present it.
 */
SearchRow *lucene_result_rows(jobject handler, uint64 *count, char **queryName)
{
    jstring volatile name = NULL;
    jlongArray volatile idsArray = NULL;
    jlongArray volatile tidsArray = NULL;
    jfloatArray volatile scoresArray = NULL;
    SearchRow *volatile rows = NULL;

    PG_TRY();
    {
        name = (jstring) (*env)->GetObjectField(env, handler, nameField);
        idsArray = (jlongArray) (*env)->GetObjectField(env, handler, idsField);
        tidsArray = (jlongArray) (*env)->GetObjectField(env, handler, tidsField);
        scoresArray = (jfloatArray) (*env)->GetObjectField(env, handler, scoresField);
        jint length = (*env)->GetIntField(env, handler, lengthField);
        java_check_exception(__func__);

        if(unlikely(length > (*env)->GetArrayLength(env, idsArray) || length > (*env)->GetArrayLength(env, scoresArray) ||
                (tidsArray != NULL && length > (*env)->GetArrayLength(env, tidsArray))))
            elog(ERROR, "%s: inconsistent search result", __func__);

        rows = (SearchRow *) MemoryContextAllocHuge(CurrentMemoryContext, (Size) Max(length, 1) * sizeof(SearchRow));

        jlong *ids = (*env)->GetLongArrayElements(env, idsArray, NULL);
        jlong *tids = tidsArray != NULL ? (*env)->GetLongArrayElements(env, tidsArray, NULL) : NULL;
        jfloat *scores = (*env)->GetFloatArrayElements(env, scoresArray, NULL);

        bool failed = ids == NULL || (tids == NULL && tidsArray != NULL) || scores == NULL;

        if(likely(!failed))
        {
            for(int i = 0; i < length; i++)
            {
                rows[i].id = ids[i];
                rows[i].tid = tids != NULL ? tids[i] : 0;
                rows[i].score = scores[i];
            }
        }

        if(ids != NULL)
            (*env)->ReleaseLongArrayElements(env, idsArray, ids, JNI_ABORT);

        if(tids != NULL)
            (*env)->ReleaseLongArrayElements(env, tidsArray, tids, JNI_ABORT);

        if(scores != NULL)
            (*env)->ReleaseFloatArrayElements(env, scoresArray, scores, JNI_ABORT);

        if(unlikely(failed))
        {
            java_check_exception(__func__);
            elog(ERROR, "out of memory");
        }

        *count = length;

        if(queryName != NULL)
            *queryName = get_query_name(name);

        JavaDeleteRef(name);
        JavaDeleteRef(idsArray);
        JavaDeleteRef(tidsArray);
        JavaDeleteRef(scoresArray);
    }
    PG_CATCH();
    {
        JavaDeleteRef(name);
        JavaDeleteRef(idsArray);
        JavaDeleteRef(tidsArray);
        JavaDeleteRef(scoresArray);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return rows;
}


/*
 * The index keeps the similarity fingerprints of the radii up to maxSimilarityRadius only, and no threshold up to 0 or
 * over 1 selects anything meaningful (a zero score marks a target whose matching exceeded the iteration limit).
 */
void check_similarity_arguments(float4 threshold, int32 radius)
{
    if(!(threshold > 0 && threshold <= 1))
        ereport(ERROR, (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                errmsg("similarity threshold must be greater than 0 and at most 1")));

    if(radius < 0 || radius > maxSimilarityRadius)
        ereport(ERROR, (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                errmsg("similarity radius must be between 0 and %d", maxSimilarityRadius)));
}


static jbyteArray create_byte_array(const char *data, size_t length)
{
    jbyteArray array = (jbyteArray) (*env)->NewByteArray(env, length);
    java_check_exception(__func__);

    (*env)->SetByteArrayRegion(env, array, 0, length, (jbyte *) data);
    java_check_exception(__func__);

    return array;
}


/*
 * A search is that of an index, by its searcher, or of the single molecule of the target.
 */
static jobject call_subsearch(jobject lucene, jbyteArray target, jbyteArray queryArray, int32 topn, bool sort, Oid search,
        Oid charge, Oid isotope, Oid radical, jobject stereoMode, Oid aromaticity, jobject tautomerMode, int64 matchingLimit,
        SearchOutput output, int64 probe, int64 pages)
{
    if(target != NULL)
        return (*env)->CallStaticObjectMethod(env, searcherClass, submatchMethod, target, queryArray,
                convert_enum_value(searchModeTable, search),
                convert_enum_value(chargeModeTable, charge),
                convert_enum_value(isotopeModeTable, isotope),
                convert_enum_value(radicalModeTable, radical),
                stereoMode,
                convert_enum_value(aromaticityModeTable, aromaticity),
                tautomerMode,
                matchingLimit);

    return (*env)->CallObjectMethod(env, lucene, subsearchMethod, queryArray, topn, sort,
            convert_enum_value(searchModeTable, search),
            convert_enum_value(chargeModeTable, charge),
            convert_enum_value(isotopeModeTable, isotope),
            convert_enum_value(radicalModeTable, radical),
            stereoMode,
            convert_enum_value(aromaticityModeTable, aromaticity),
            tautomerMode,
            matchingLimit,
            (jint) output,
            (jlong) probe,
            (jlong) pages);
}


static jobject subsearch(jobject lucene, const char *molecule, size_t moleculeLength, VarChar *query, int32 topn, bool sort,
        Oid search, Oid charge, Oid isotope, Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit,
        SearchOutput output, int64 probe, int64 pages)
{
    jbyteArray volatile target = NULL;
    jbyteArray volatile queryArray = NULL;
    jobject volatile handler = NULL;

    PG_TRY();
    {
        if(molecule != NULL)
            target = create_byte_array(molecule, moleculeLength);

        queryArray = create_byte_array(VARDATA(query), VARSIZE(query) - VARHDRSZ);

        jobject stereoMode = convert_enum_value(stereoModeTable, stereo);
        jobject tautomerMode = convert_enum_value(tautomerModeTable, tautomers);
        char *message;

        handler = call_subsearch(lucene, target, queryArray, topn, sort, search, charge, isotope, radical, stereoMode,
                aromaticity, tautomerMode, matchingLimit, output, probe, pages);

        if(tautomers != tautomerModeTable[0].oid && (message = take_exception_message(tautomerExceptionClass)) != NULL)
        {
            elog(WARNING, "tautomers cannot be generated: %s", message);

            tautomerMode = tautomerModeTable[0].object;
            handler = call_subsearch(lucene, target, queryArray, topn, sort, search, charge, isotope, radical, stereoMode,
                    aromaticity, tautomerMode, matchingLimit, output, probe, pages);
        }

        if(stereo == stereoModeTable[1].oid && (message = take_exception_message(inchiExceptionClass)) != NULL)
        {
            elog(WARNING, "stereo cannot be determined: %s", message);

            stereoMode = stereoModeTable[0].object;
            tautomerMode = tautomerModeTable[0].object;
            handler = call_subsearch(lucene, target, queryArray, topn, sort, search, charge, isotope, radical, stereoMode,
                    aromaticity, tautomerMode, matchingLimit, output, probe, pages);
        }

        java_check_exception("lucene_subsearch");

        JavaDeleteRef(queryArray);
        JavaDeleteRef(target);
    }
    PG_CATCH();
    {
        JavaDeleteRef(queryArray);
        JavaDeleteRef(target);
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return handler;
}


/*
 * Searches an index for the keys of its documents. An index of the access method can be asked instead for the
 * identifiers that it keeps for its rows, by which hits of the same score are ordered then, and for the addresses of
 * the rows together with them.
 *
 * A search of an index of the access method may be let only probe the index, when its first rows may be enough: given
 * the number of rows to probe for and the number of the pages of the table, a query that is estimated to find many
 * times more rows is searched only among the rows at the start of the table (lucene_result_covered).
 */
jobject lucene_subsearch(jobject lucene, VarChar *query, int32 topn, bool sort, Oid search, Oid charge,
        Oid isotope, Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit, SearchOutput output,
        int64 probe, int64 pages)
{
    return subsearch(lucene, NULL, 0, query, topn, sort, search, charge, isotope, radical, stereo, aromaticity, tautomers,
            matchingLimit, output, probe, pages);
}


/*
 * The bound of the addresses that a search has covered: a search that only probed its index has found the rows of the
 * addresses below the bound, any other search the rows of all addresses (the bound is PG_INT64_MAX).
 */
int64 lucene_result_covered(jobject handler)
{
    return (*env)->GetLongField(env, handler, coveredField);
}


/*
 * Estimates the number of the molecules that a substructure query finds in an index, for the planner; negative when
 * it cannot be told, like for a query that cannot be read.
 */
double lucene_subestimate(jobject lucene, VarChar *query, Oid search, Oid charge, Oid isotope, Oid radical, Oid stereo,
        Oid aromaticity, Oid tautomers, int64 matchingLimit)
{
    jbyteArray volatile queryArray = NULL;
    jlong volatile estimate = -1;

    PG_TRY();
    {
        queryArray = create_byte_array(VARDATA(query), VARSIZE(query) - VARHDRSZ);

        estimate = (*env)->CallLongMethod(env, lucene, subestimateMethod, queryArray,
                convert_enum_value(searchModeTable, search),
                convert_enum_value(chargeModeTable, charge),
                convert_enum_value(isotopeModeTable, isotope),
                convert_enum_value(radicalModeTable, radical),
                convert_enum_value(stereoModeTable, stereo),
                convert_enum_value(aromaticityModeTable, aromaticity),
                convert_enum_value(tautomerModeTable, tautomers),
                matchingLimit);

        java_check_exception(__func__);

        JavaDeleteRef(queryArray);
    }
    PG_CATCH();
    {
        JavaDeleteRef(queryArray);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return estimate;
}


/*
 * Searches the molecule of the given molfile as an index of that molecule alone would be searched.
 */
jobject lucene_submatch(const char *molecule, size_t length, VarChar *query, Oid search, Oid charge, Oid isotope,
        Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit)
{
    lucene_search_init();

    return subsearch(NULL, molecule, length, query, -1, false, search, charge, isotope, radical, stereo, aromaticity,
            tautomers, matchingLimit, SEARCH_KEYS, 0, 0);
}


/*
 * Estimates the number of the molecules that a similarity query finds in an index, for the planner; negative when it
 * cannot be told, like for a query that cannot be read.
 */
double lucene_simestimate(jobject lucene, VarChar *query, float4 threshold, int32 radius, Oid aromaticity, Oid tautomers)
{
    jbyteArray volatile queryArray = NULL;
    jlong volatile estimate = -1;

    PG_TRY();
    {
        queryArray = create_byte_array(VARDATA(query), VARSIZE(query) - VARHDRSZ);

        estimate = (*env)->CallLongMethod(env, lucene, simestimateMethod, queryArray, threshold, radius,
                convert_enum_value(aromaticityModeTable, aromaticity),
                convert_enum_value(tautomerModeTable, tautomers));

        java_check_exception(__func__);

        JavaDeleteRef(queryArray);
    }
    PG_CATCH();
    {
        JavaDeleteRef(queryArray);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return estimate;
}


static jobject call_simsearch(jobject lucene, jbyteArray target, jbyteArray queryArray, int32 topn, bool sort,
        float4 threshold, int32 radius, Oid aromaticity, jobject tautomerMode, SearchOutput output)
{
    if(target != NULL)
        return (*env)->CallStaticObjectMethod(env, searcherClass, simmatchMethod, target, queryArray, threshold, radius,
                convert_enum_value(aromaticityModeTable, aromaticity), tautomerMode);

    return (*env)->CallObjectMethod(env, lucene, simsearchMethod, queryArray, topn, sort, threshold, radius,
            convert_enum_value(aromaticityModeTable, aromaticity), tautomerMode, (jint) output);
}


static jobject simsearch(jobject lucene, const char *molecule, size_t moleculeLength, VarChar *query, int32 topn, bool sort,
        float4 threshold, int32 radius, Oid aromaticity, Oid tautomers, SearchOutput output)
{
    jbyteArray volatile target = NULL;
    jbyteArray volatile queryArray = NULL;
    jobject volatile handler = NULL;

    PG_TRY();
    {
        if(molecule != NULL)
            target = create_byte_array(molecule, moleculeLength);

        queryArray = create_byte_array(VARDATA(query), VARSIZE(query) - VARHDRSZ);

        char *message;

        handler = call_simsearch(lucene, target, queryArray, topn, sort, threshold, radius, aromaticity,
                convert_enum_value(tautomerModeTable, tautomers), output);

        if(tautomers != tautomerModeTable[0].oid && (message = take_exception_message(tautomerExceptionClass)) != NULL)
        {
            elog(WARNING, "tautomers cannot be generated: %s", message);

            handler = call_simsearch(lucene, target, queryArray, topn, sort, threshold, radius, aromaticity,
                    tautomerModeTable[0].object, output);
        }

        java_check_exception("lucene_simsearch");

        JavaDeleteRef(queryArray);
        JavaDeleteRef(target);
    }
    PG_CATCH();
    {
        JavaDeleteRef(queryArray);
        JavaDeleteRef(target);
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return handler;
}


jobject lucene_simsearch(jobject lucene, VarChar *query, int32 topn, bool sort, float4 threshold, int32 radius,
        Oid aromaticity, Oid tautomers, SearchOutput output)
{
    return simsearch(lucene, NULL, 0, query, topn, sort, threshold, radius, aromaticity, tautomers, output);
}


/*
 * Searches the molecule of the given molfile as an index of that molecule alone would be searched.
 */
jobject lucene_simmatch(const char *molecule, size_t length, VarChar *query, float4 threshold, int32 radius,
        Oid aromaticity, Oid tautomers)
{
    lucene_search_init();
    check_similarity_arguments(threshold, radius);

    return simsearch(NULL, molecule, length, query, -1, false, threshold, radius, aromaticity, tautomers, SEARCH_KEYS);
}


/*
 * Tells whether the search of a single molecule has found it. A zero score marks a molecule whose matching exceeded
 * the iteration limit, which is reported and taken for not found, as the searches of the indexes leave such out.
 */
bool lucene_result_matched(jobject handler)
{
    jint length = (*env)->GetIntField(env, handler, lengthField);

    if(length == 0)
        return false;

    jfloatArray scoresArray = (jfloatArray) (*env)->GetObjectField(env, handler, scoresField);
    jfloat score = 0;

    (*env)->GetFloatArrayRegion(env, scoresArray, 0, 1, &score);
    java_check_exception(__func__);

    JavaDeleteRef(scoresArray);

    if(score == 0)
    {
        elog(NOTICE, "isomorphism: iteration limit exceeded");
        return false;
    }

    return true;
}


PG_FUNCTION_INFO_V1(index_size);
Datum index_size(PG_FUNCTION_ARGS)
{
    VarChar *index = PG_GETARG_VARCHAR_P(0);

    jobject lucene = lucene_get(index);
    int32 size;

    if(lucene == NULL && (lucene = sachem_index_searcher(index)) == NULL)
        raise_missing_index(index);

    PG_TRY();
    {
        size = lucene_index_size(lucene);

        lucene_free(lucene);
    }
    PG_CATCH();
    {
        lucene_free(lucene);
        PG_RE_THROW();
    }
    PG_END_TRY();

    PG_RETURN_INT32(size);
}


PG_FUNCTION_INFO_V1(substructure_search);
Datum substructure_search(PG_FUNCTION_ARGS)
{
    VarChar *index = PG_GETARG_VARCHAR_P(0);
    VarChar *query = PG_GETARG_VARCHAR_P(1);
    Oid search = PG_GETARG_OID(2);
    Oid charge = PG_GETARG_OID(3);
    Oid isotope = PG_GETARG_OID(4);
    Oid radical = PG_GETARG_OID(5);
    Oid stereo = PG_GETARG_OID(6);
    Oid aromaticity = PG_GETARG_OID(7);
    Oid tautomers = PG_GETARG_OID(8);
    int32 topn = PG_GETARG_INT32(9);
    bool sort = PG_GETARG_BOOL(10);
    int64 matchingLimit = PG_GETARG_INT64(11);

    TupleDesc desc;
    Tuplestorestate *store = init_result_store(fcinfo, &desc);

    jobject lucene = lucene_get(index);
    jobject volatile handler = NULL;

    /* a name that the configuration does not have is taken for the name of an index of the access method */
    if(lucene == NULL)
    {
        if(!sachem_index_subsearch(index, store, desc, query, topn, sort, search, charge, isotope, radical, stereo,
                aromaticity, tautomers, matchingLimit))
            raise_missing_index(index);

        return (Datum) 0;
    }

    PG_TRY();
    {
        handler = lucene_subsearch(lucene, query, topn, sort, search, charge, isotope, radical, stereo, aromaticity,
                tautomers, matchingLimit, SEARCH_KEYS, 0, 0);

        store_search_result(store, desc, index, handler);

        JavaDeleteRef(handler);
        lucene_free(lucene);
    }
    PG_CATCH();
    {
        JavaDeleteRef(handler);
        lucene_free(lucene);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return (Datum) 0;
}


PG_FUNCTION_INFO_V1(similarity_search);
Datum similarity_search(PG_FUNCTION_ARGS)
{
    VarChar *index = PG_GETARG_VARCHAR_P(0);
    VarChar *query = PG_GETARG_VARCHAR_P(1);
    float4 threshold = PG_GETARG_FLOAT4(2);
    int32 radius = PG_GETARG_INT32(3);
    Oid aromaticity = PG_GETARG_OID(4);
    Oid tautomers = PG_GETARG_OID(5);
    int32 topn = PG_GETARG_INT32(6);
    bool sort = PG_GETARG_BOOL(7);

    lucene_search_init();
    check_similarity_arguments(threshold, radius);

    TupleDesc desc;
    Tuplestorestate *store = init_result_store(fcinfo, &desc);

    jobject lucene = lucene_get(index);
    jobject volatile handler = NULL;

    if(lucene == NULL)
    {
        if(!sachem_index_simsearch(index, store, desc, query, topn, sort, threshold, radius, aromaticity, tautomers))
            raise_missing_index(index);

        return (Datum) 0;
    }

    PG_TRY();
    {
        handler = lucene_simsearch(lucene, query, topn, sort, threshold, radius, aromaticity, tautomers, SEARCH_KEYS);

        store_search_result(store, desc, index, handler);

        JavaDeleteRef(handler);
        lucene_free(lucene);
    }
    PG_CATCH();
    {
        JavaDeleteRef(handler);
        lucene_free(lucene);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return (Datum) 0;
}


PG_FUNCTION_INFO_V1(similarity);
Datum similarity(PG_FUNCTION_ARGS)
{
    VarChar *mol1 = PG_GETARG_VARCHAR_P(0);
    VarChar *mol2 = PG_GETARG_VARCHAR_P(1);
    int32 radius = PG_GETARG_INT32(2);
    Oid aromaticity = PG_GETARG_OID(3);

    jbyteArray volatile mol1Array = NULL;
    jbyteArray volatile mol2Array = NULL;
    float4 similarity;

    lucene_search_init();
    check_similarity_arguments(1, radius);

    PG_TRY();
    {
        size_t length1 = VARSIZE(mol1) - VARHDRSZ;

        mol1Array = (jbyteArray) (*env)->NewByteArray(env, length1);
        java_check_exception(__func__);

        (*env)->SetByteArrayRegion(env, mol1Array, 0, length1, (jbyte *) VARDATA(mol1));
        java_check_exception(__func__);


        size_t length2 = VARSIZE(mol2) - VARHDRSZ;

        mol2Array = (jbyteArray) (*env)->NewByteArray(env, length2);
        java_check_exception(__func__);

        (*env)->SetByteArrayRegion(env, mol2Array, 0, length2, (jbyte *) VARDATA(mol2));
        java_check_exception(__func__);


        similarity = (*env)->CallStaticFloatMethod(env, searcherClass, similarityMethod, mol1Array, mol2Array, radius,
                convert_enum_value(aromaticityModeTable, aromaticity));

        java_check_exception(__func__);

        JavaDeleteRef(mol2Array);
        JavaDeleteRef(mol1Array);
    }
    PG_CATCH();
    {
        JavaDeleteRef(mol2Array);
        JavaDeleteRef(mol1Array);

        PG_RE_THROW();
    }
    PG_END_TRY();

    PG_RETURN_FLOAT4(similarity);
}
