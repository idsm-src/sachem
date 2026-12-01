#include <postgres.h>
#include <catalog/pg_type.h>
#include <catalog/namespace.h>
#include <executor/spi.h>
#include <utils/memutils.h>
#include <utils/tuplestore.h>
#include <funcapi.h>
#include <math.h>
#include "enum.h"
#include "java.h"
#include "sachem.h"


static bool initialized = false;
static SPIPlanPtr configQueryPlan = NULL;

static EnumValue searchModeTable[2];
static EnumValue chargeModeTable[3];
static EnumValue isotopeModeTable[3];
static EnumValue radicalModeTable[3];
static EnumValue stereoModeTable[2];
static EnumValue aromaticityModeTable[3];
static EnumValue tautomerModeTable[2];

/* the greatest radius of the similarity fingerprints that an index keeps (Settings.maximumSimilarityDepth) */
static int32 maxSimilarityRadius;

static jclass searcherClass;
static jclass cdkExceptionClass;
static jclass inchiExceptionClass;
static jclass tautomerExceptionClass;
static jmethodID getMessageMethod;
static jmethodID getMethod;
static jmethodID indexSizeMethod;
static jmethodID subsearchMethod;
static jmethodID simsearchMethod;
static jmethodID similarityMethod;
static jfieldID nameField;
static jfieldID lengthField;
static jfieldID idsField;
static jfieldID scoresField;


static void lucene_search_init(void)
{
    if(likely(initialized))
        return;

    java_init();

    Oid spaceid = LookupExplicitNamespace("sachem", false);


    /* search modes */
    {
        Oid typoid = LookupExplicitEnumType(spaceid, "search_mode");

        jclass enumClass = (*env)->FindClass(env, "cz/iocb/sachem/molecule/SearchMode");
        java_check_exception(__func__);

        const char* const values[] = { "SUBSTRUCTURE", "EXACT" };

        for(int i = 0; i < 2; i++)
        {
            searchModeTable[i].oid = LookupExplicitEnumValue(typoid, values[i]);
            searchModeTable[i].object = LookupJavaEnumValue(enumClass, values[i], "Lcz/iocb/sachem/molecule/SearchMode;");
        }
    }


    /* charge modes */
    {
        Oid typoid = LookupExplicitEnumType(spaceid, "charge_mode");

        jclass enumClass = (*env)->FindClass(env, "cz/iocb/sachem/molecule/ChargeMode");
        java_check_exception(__func__);

        const char* const values[] = { "IGNORE", "DEFAULT_AS_UNCHARGED", "DEFAULT_AS_ANY" };

        for(int i = 0; i < 3; i++)
        {
            chargeModeTable[i].oid = LookupExplicitEnumValue(typoid, values[i]);
            chargeModeTable[i].object = LookupJavaEnumValue(enumClass, values[i], "Lcz/iocb/sachem/molecule/ChargeMode;");
        }
    }


    /* isotope modes */
    {
        Oid typoid = LookupExplicitEnumType(spaceid, "isotope_mode");

        jclass enumClass = (*env)->FindClass(env, "cz/iocb/sachem/molecule/IsotopeMode");
        java_check_exception(__func__);

        const char* const values[] = { "IGNORE", "DEFAULT_AS_STANDARD", "DEFAULT_AS_ANY" };

        for(int i = 0; i < 3; i++)
        {
            isotopeModeTable[i].oid = LookupExplicitEnumValue(typoid, values[i]);
            isotopeModeTable[i].object = LookupJavaEnumValue(enumClass, values[i], "Lcz/iocb/sachem/molecule/IsotopeMode;");
        }
    }


    /* radical modes */
    {
        Oid typoid = LookupExplicitEnumType(spaceid, "radical_mode");

        jclass enumClass = (*env)->FindClass(env, "cz/iocb/sachem/molecule/RadicalMode");
        java_check_exception(__func__);

        const char* const values[] = { "IGNORE", "DEFAULT_AS_STANDARD", "DEFAULT_AS_ANY" };

        for(int i = 0; i < 3; i++)
        {
            radicalModeTable[i].oid = LookupExplicitEnumValue(typoid, values[i]);
            radicalModeTable[i].object = LookupJavaEnumValue(enumClass, values[i], "Lcz/iocb/sachem/molecule/RadicalMode;");
        }
    }


    /* stereo modes */
    {
        Oid typoid = LookupExplicitEnumType(spaceid, "stereo_mode");

        jclass enumClass = (*env)->FindClass(env, "cz/iocb/sachem/molecule/StereoMode");
        java_check_exception(__func__);

        const char* const values[] = { "IGNORE", "STRICT" };

        for(int i = 0; i < 2; i++)
        {
            stereoModeTable[i].oid = LookupExplicitEnumValue(typoid, values[i]);
            stereoModeTable[i].object = LookupJavaEnumValue(enumClass, values[i], "Lcz/iocb/sachem/molecule/StereoMode;");
        }
    }


    /* aromaticity modes */
    {
        Oid typoid = LookupExplicitEnumType(spaceid, "aromaticity_mode");

        jclass enumClass = (*env)->FindClass(env, "cz/iocb/sachem/molecule/AromaticityMode");
        java_check_exception(__func__);

        const char* const values[] = { "PRESERVE", "DETECT", "AUTO" };

        for(int i = 0; i < 3; i++)
        {
            aromaticityModeTable[i].oid = LookupExplicitEnumValue(typoid, values[i]);
            aromaticityModeTable[i].object = LookupJavaEnumValue(enumClass, values[i], "Lcz/iocb/sachem/molecule/AromaticityMode;");
        }
    }


    /* tautomer modes */
    {
        Oid typoid = LookupExplicitEnumType(spaceid, "tautomer_mode");

        jclass enumClass = (*env)->FindClass(env, "cz/iocb/sachem/molecule/TautomerMode");
        java_check_exception(__func__);

        const char* const values[] = { "IGNORE", "INCHI" };

        for(int i = 0; i < 2; i++)
        {
            tautomerModeTable[i].oid = LookupExplicitEnumValue(typoid, values[i]);
            tautomerModeTable[i].object = LookupJavaEnumValue(enumClass, values[i], "Lcz/iocb/sachem/molecule/TautomerMode;");
        }
    }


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

    getMethod = (*env)->GetStaticMethodID(env, searcherClass, "get", "(Ljava/lang/String;Ljava/lang/String;I)Lcz/iocb/sachem/lucene/Searcher;");
    java_check_exception(__func__);

    indexSizeMethod = (*env)->GetMethodID(env, searcherClass, "indexSize", "()I");
    java_check_exception(__func__);

    subsearchMethod = (*env)->GetMethodID(env, searcherClass, "subsearch", "([BIZLcz/iocb/sachem/molecule/SearchMode;Lcz/iocb/sachem/molecule/ChargeMode;Lcz/iocb/sachem/molecule/IsotopeMode;Lcz/iocb/sachem/molecule/RadicalMode;Lcz/iocb/sachem/molecule/StereoMode;Lcz/iocb/sachem/molecule/AromaticityMode;Lcz/iocb/sachem/molecule/TautomerMode;J)Lcz/iocb/sachem/lucene/SearchResult;");
    java_check_exception(__func__);

    simsearchMethod = (*env)->GetMethodID(env, searcherClass, "simsearch", "([BIZFILcz/iocb/sachem/molecule/AromaticityMode;Lcz/iocb/sachem/molecule/TautomerMode;)Lcz/iocb/sachem/lucene/SearchResult;");
    java_check_exception(__func__);

    similarityMethod = (*env)->GetStaticMethodID(env, searcherClass, "similarity", "([B[BILcz/iocb/sachem/molecule/AromaticityMode;)F");
    java_check_exception(__func__);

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

    idsField = (*env)->GetFieldID(env, resultClass, "ids", "[I");
    java_check_exception(__func__);

    scoresField = (*env)->GetFieldID(env, resultClass, "scores", "[F");
    java_check_exception(__func__);


    initialized = true;
}


static jobject lucene_get(VarChar *index)
{
    lucene_search_init();


    IndexConfig config = get_index_config(configQueryPlan, index);
    int32 version = config.version;
    int32 threads = config.threads;


    jstring name = NULL;
    jstring folder = NULL;
    jobject instance = NULL;

    PG_TRY();
    {
        name = (*env)->NewStringUTF(env, text_to_cstring(index));
        java_check_exception(__func__);

        folder = (*env)->NewStringUTF(env, get_index_path(text_to_cstring(index), version));
        java_check_exception(__func__);

        instance = (*env)->CallStaticObjectMethod(env, searcherClass, getMethod, name, folder, threads);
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


static void lucene_free(jobject lucene)
{
    JavaDeleteRef(lucene);
}


static int32 lucene_index_size(jobject lucene)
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
static Tuplestorestate *init_result_store(FunctionCallInfo fcinfo, TupleDesc *desc)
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


static void store_search_result(Tuplestorestate *store, TupleDesc desc, VarChar *index, jobject handler)
{
    jstring volatile name = NULL;
    jintArray volatile idsArray = NULL;
    jfloatArray volatile scoresArray = NULL;
    jint *volatile ids = NULL;
    jfloat *volatile scores = NULL;

    PG_TRY();
    {
        name = (jstring) (*env)->GetObjectField(env, handler, nameField);
        idsArray = (jintArray) (*env)->GetObjectField(env, handler, idsField);
        scoresArray = (jfloatArray) (*env)->GetObjectField(env, handler, scoresField);
        jint length = (*env)->GetIntField(env, handler, lengthField);
        java_check_exception(__func__);

        if(unlikely(length > (*env)->GetArrayLength(env, idsArray) || length > (*env)->GetArrayLength(env, scoresArray)))
            elog(ERROR, "%s: inconsistent search result", __func__);

        ids = (*env)->GetIntArrayElements(env, idsArray, NULL);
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
                    const char *mstr = name != NULL ? (*env)->GetStringUTFChars(env, name, NULL) : NULL;

                    if(mstr == NULL)
                    {
                        (*env)->ExceptionClear(env);
                        queryName = "<unknown>";
                    }
                    else
                    {
                        queryName = mstr[0] == '\0' ? "<unnamed>" : psprintf("'%s'", mstr);
                        (*env)->ReleaseStringUTFChars(env, name, mstr);
                    }
                }

                elog(NOTICE, "%s: isomorphism: iteration limit exceeded for target %i in index '%s'", queryName, ids[i], indexName);
                continue;
            }

            Datum values[2] = { Int32GetDatum(ids[i]), Float4GetDatum(scores[i]) };
            bool nulls[2] = { false, false };

            tuplestore_putvalues(store, desc, values, nulls);
        }

        JavaDeleteIntegerArray(idsArray, ids, JNI_ABORT);
        JavaDeleteFloatArray(scoresArray, scores, JNI_ABORT);
        JavaDeleteRef(name);
    }
    PG_CATCH();
    {
        JavaDeleteIntegerArray(idsArray, ids, JNI_ABORT);
        JavaDeleteFloatArray(scoresArray, scores, JNI_ABORT);
        JavaDeleteRef(name);

        PG_RE_THROW();
    }
    PG_END_TRY();
}


/*
 * The index keeps the similarity fingerprints of the radii up to maxSimilarityRadius only, and no threshold up to 0 or
 * over 1 selects anything meaningful (a zero score marks a target whose matching exceeded the iteration limit).
 */
static void check_similarity_arguments(float4 threshold, int32 radius)
{
    if(!(threshold > 0 && threshold <= 1))
        ereport(ERROR, (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                errmsg("similarity threshold must be greater than 0 and at most 1")));

    if(radius < 0 || radius > maxSimilarityRadius)
        ereport(ERROR, (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                errmsg("similarity radius must be between 0 and %d", maxSimilarityRadius)));
}


static jobject call_subsearch(jobject lucene, jbyteArray queryArray, int32 topn, bool sort, Oid search, Oid charge,
        Oid isotope, Oid radical, jobject stereoMode, Oid aromaticity, jobject tautomerMode, int64 matchingLimit)
{
    return (*env)->CallObjectMethod(env, lucene, subsearchMethod, queryArray, topn, sort,
            ConvertEnumValue(searchModeTable, search),
            ConvertEnumValue(chargeModeTable, charge),
            ConvertEnumValue(isotopeModeTable, isotope),
            ConvertEnumValue(radicalModeTable, radical),
            stereoMode,
            ConvertEnumValue(aromaticityModeTable, aromaticity),
            tautomerMode,
            matchingLimit);
}


static jobject lucene_subsearch(jobject lucene, VarChar *query, int32 topn, bool sort, Oid search, Oid charge,
        Oid isotope, Oid radical, Oid stereo, Oid aromaticity, Oid tautomers, int64 matchingLimit)
{
    jbyteArray volatile queryArray = NULL;
    jobject volatile handler = NULL;

    PG_TRY();
    {
        size_t length = VARSIZE(query) - VARHDRSZ;

        queryArray = (jbyteArray) (*env)->NewByteArray(env, length);
        java_check_exception(__func__);

        (*env)->SetByteArrayRegion(env, queryArray, 0, length, (jbyte *) VARDATA(query));
        java_check_exception(__func__);

        jobject stereoMode = ConvertEnumValue(stereoModeTable, stereo);
        jobject tautomerMode = ConvertEnumValue(tautomerModeTable, tautomers);
        char *message;

        handler = call_subsearch(lucene, queryArray, topn, sort, search, charge, isotope, radical, stereoMode,
                aromaticity, tautomerMode, matchingLimit);

        if(tautomers == tautomerModeTable[1].oid && (message = take_exception_message(tautomerExceptionClass)) != NULL)
        {
            elog(WARNING, "tautomers cannot be generated: %s", message);

            tautomerMode = tautomerModeTable[0].object;
            handler = call_subsearch(lucene, queryArray, topn, sort, search, charge, isotope, radical, stereoMode,
                    aromaticity, tautomerMode, matchingLimit);
        }

        if(stereo == stereoModeTable[1].oid && (message = take_exception_message(inchiExceptionClass)) != NULL)
        {
            elog(WARNING, "stereo cannot be determined: %s", message);

            stereoMode = stereoModeTable[0].object;
            tautomerMode = tautomerModeTable[0].object;
            handler = call_subsearch(lucene, queryArray, topn, sort, search, charge, isotope, radical, stereoMode,
                    aromaticity, tautomerMode, matchingLimit);
        }

        java_check_exception(__func__);

        JavaDeleteRef(queryArray);
    }
    PG_CATCH();
    {
        JavaDeleteRef(queryArray);
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return handler;
}


static jobject lucene_simsearch(jobject lucene, VarChar *query, int32 topn, bool sort, float4 threshold, int32 radius,
        Oid aromaticity, Oid tautomers)
{
    jbyteArray volatile queryArray = NULL;
    jobject volatile handler = NULL;

    PG_TRY();
    {
        size_t length = VARSIZE(query) - VARHDRSZ;

        queryArray = (jbyteArray) (*env)->NewByteArray(env, length);
        java_check_exception(__func__);

        (*env)->SetByteArrayRegion(env, queryArray, 0, length, (jbyte *) VARDATA(query));
        java_check_exception(__func__);

        char *message;

        handler = (*env)->CallObjectMethod(env, lucene, simsearchMethod, queryArray, topn, sort, threshold, radius,
                ConvertEnumValue(aromaticityModeTable, aromaticity),
                ConvertEnumValue(tautomerModeTable, tautomers));

        if(tautomers == tautomerModeTable[1].oid && (message = take_exception_message(tautomerExceptionClass)) != NULL)
        {
            elog(WARNING, "tautomers cannot be generated: %s", message);

            handler = (*env)->CallObjectMethod(env, lucene, simsearchMethod, queryArray, topn, sort, threshold, radius,
                    ConvertEnumValue(aromaticityModeTable, aromaticity),
                    tautomerModeTable[0].object);
        }

        java_check_exception(__func__);

        JavaDeleteRef(queryArray);
    }
    PG_CATCH();
    {
        JavaDeleteRef(queryArray);
        JavaDeleteRef(handler);

        PG_RE_THROW();
    }
    PG_END_TRY();

    return handler;
}


PG_FUNCTION_INFO_V1(index_size);
Datum index_size(PG_FUNCTION_ARGS)
{
    VarChar *index = PG_GETARG_VARCHAR_P(0);

    jobject lucene = lucene_get(index);
    int32 size;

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

    PG_TRY();
    {
        handler = lucene_subsearch(lucene, query, topn, sort, search, charge, isotope, radical, stereo, aromaticity,
                tautomers, matchingLimit);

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

    PG_TRY();
    {
        handler = lucene_simsearch(lucene, query, topn, sort, threshold, radius, aromaticity, tautomers);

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

    jbyteArray mol1Array = NULL;
    jbyteArray mol2Array = NULL;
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
                ConvertEnumValue(aromaticityModeTable, aromaticity));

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
