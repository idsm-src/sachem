#include <stdlib.h>
#include <math.h>
#include <jni.h>
#include "molecule.h"
#include "isomorphism.h"


static jclass byteBufferClass;
static jclass outOfMemoryErrorClass;
static jclass iterationLimitExceededExceptionClass;
static jclass queryCancelExceptionClass;
static jclass illegalStateExceptionClass;
static jmethodID allocateDirectMethod;
static jmethodID outOfMemoryErrorConstructor;
static jmethodID iterationLimitExceededExceptionConstructor;
static jmethodID queryCancelExceptionConstructor;


static void throw_out_of_memory_error(JNIEnv *env)
{
    jobject error = (*env)->NewObject(env, outOfMemoryErrorClass, outOfMemoryErrorConstructor);

    if(!(*env)->ExceptionCheck(env))
        (*env)->Throw(env, error);
}


/*
 * A molecule that does not fit into the structures of the matcher (an atom with more neighbours than a bond list
 * holds) is refused by an exception, which ends the search with an error instead of a crash of the backend.
 */
static void throw_illegal_molecule_exception(JNIEnv *env, const char *message)
{
    if(!(*env)->ExceptionCheck(env))
        (*env)->ThrowNew(env, illegalStateExceptionClass, message);
}


static jobject JNICALL native_isomorphism_create(JNIEnv *env, jclass clazz, jbyteArray queryArray, jbooleanArray restHArray, jbyteArray tautomerismArray, jbyteArray smartsArray, jint searchMode, jint chargeMode, jint isotopeMode, jint radicalMode, jint stereoMode)
{
    uint8_t *query = (uint8_t *) (*env)->GetByteArrayElements(env, queryArray, NULL);

    if(unlikely(query == NULL))
    {
        throw_out_of_memory_error(env);
        return NULL;
    }

    uint8_t *restH = NULL;

    if(restHArray != NULL)
    {
        restH = (uint8_t *) (*env)->GetBooleanArrayElements(env, restHArray, NULL);

        if(unlikely(restH == NULL))
        {
            (*env)->ReleaseByteArrayElements(env, queryArray, (jbyte *) query, JNI_ABORT);
            throw_out_of_memory_error(env);
            return NULL;
        }
    }

    /* the tautomerism of a query that stands for all its tautomers */
    uint8_t *tautomerism = NULL;

    if(tautomerismArray != NULL)
    {
        tautomerism = (uint8_t *) (*env)->GetByteArrayElements(env, tautomerismArray, NULL);

        if(unlikely(tautomerism == NULL))
        {
            (*env)->ReleaseByteArrayElements(env, queryArray, (jbyte *) query, JNI_ABORT);

            if(restHArray != NULL)
                (*env)->ReleaseBooleanArrayElements(env, restHArray, (jboolean *) restH, JNI_ABORT);

            throw_out_of_memory_error(env);
            return NULL;
        }
    }

    /* the patterns of a query that is a SMARTS pattern */
    uint8_t *smarts = NULL;

    if(smartsArray != NULL)
    {
        smarts = (uint8_t *) (*env)->GetByteArrayElements(env, smartsArray, NULL);

        if(unlikely(smarts == NULL))
        {
            (*env)->ReleaseByteArrayElements(env, queryArray, (jbyte *) query, JNI_ABORT);

            if(restHArray != NULL)
                (*env)->ReleaseBooleanArrayElements(env, restHArray, (jboolean *) restH, JNI_ABORT);

            if(tautomerismArray != NULL)
                (*env)->ReleaseByteArrayElements(env, tautomerismArray, (jbyte *) tautomerism, JNI_ABORT);

            throw_out_of_memory_error(env);
            return NULL;
        }
    }

    /* the atoms of a SMARTS pattern are matched with the heavy atoms of a molecule, whose hydrogens they only count */
    bool extended = smarts == NULL && molecule_is_extended_search_needed(query, searchMode != SEARCH_EXACT, chargeMode != CHARGE_IGNORE, isotopeMode != ISOTOPE_IGNORE, radicalMode != RADICAL_IGNORE);

    size_t isosize = vf2state_mem_size(query, extended);
    size_t molsize = molecule_mem_size(query, restH, extended, chargeMode != CHARGE_IGNORE, isotopeMode != ISOTOPE_IGNORE, radicalMode != RADICAL_IGNORE, stereoMode != STEREO_IGNORE, true, false, false, false);
    size_t tautsize = tautomerism != NULL ? tautomerism_mem_size(tautomerism, (query[0] << 8 | query[1]) + (query[2] << 8 | query[3]) + (extended ? query[4] << 8 | query[5] : 0),
            (query[6] << 8 | query[7]) + (extended ? query[4] << 8 | query[5] : 0)) : 0;

    size_t smartsize = smarts != NULL ? smarts_mem_size(smarts) : 0;

    jobject buffer = (*env)->CallStaticObjectMethod(env, byteBufferClass, allocateDirectMethod, (jint) (isosize + molsize + tautsize + smartsize));

    if(likely(!(*env)->ExceptionCheck(env)))
    {
        void *memory = (*env)->GetDirectBufferAddress(env, buffer);
        Molecule *molecule = molecule_create(memory + isosize, query, restH, extended, chargeMode != CHARGE_IGNORE, isotopeMode != ISOTOPE_IGNORE, radicalMode != RADICAL_IGNORE, stereoMode != STEREO_IGNORE, true, false, false, false);

        if(likely(molecule != NULL))
        {
            VF2State *isomorphism = vf2state_create(memory, molecule, searchMode, chargeMode, isotopeMode, radicalMode, stereoMode);

            if(tautomerism != NULL)
                vf2state_set_tautomerism(isomorphism, tautomerism_create(memory + isosize + molsize, tautomerism, molecule));

            if(smarts != NULL && smarts_create(memory + isosize + molsize + tautsize, smarts, isomorphism) == NULL)
                throw_illegal_molecule_exception(env, "the query pattern has an atom with too many neighbours");
        }
        else
        {
            throw_illegal_molecule_exception(env, "the query molecule has an atom with too many neighbours");
        }
    }

    (*env)->ReleaseByteArrayElements(env, queryArray, (jbyte *) query, JNI_ABORT);

    if(restHArray != NULL)
        (*env)->ReleaseBooleanArrayElements(env, restHArray, (jboolean *) restH, JNI_ABORT);

    if(tautomerismArray != NULL)
        (*env)->ReleaseByteArrayElements(env, tautomerismArray, (jbyte *) tautomerism, JNI_ABORT);

    if(smartsArray != NULL)
        (*env)->ReleaseByteArrayElements(env, smartsArray, (jbyte *) smarts, JNI_ABORT);

    return buffer;
}


static jfloat JNICALL native_isomorphism_match(JNIEnv *env, jclass clazz, jobject buffer, jbyteArray targetArray, jlong limit)
{
    VF2State *isomorphism = (VF2State *) (*env)->GetDirectBufferAddress(env, buffer);
    uint8_t *target = (uint8_t *) (*env)->GetByteArrayElements(env, targetArray, NULL);

    if(unlikely(target == NULL))
    {
        throw_out_of_memory_error(env);
        return -INFINITY;
    }

    if(isomorphism->searchMode == SEARCH_EXACT && isomorphism->query->sgroups == NULL && molecule_has_sgroup(target))
    {
        (*env)->ReleaseByteArrayElements(env, targetArray, (jbyte *) target, JNI_ABORT);
        return NAN;
    }

    /* the mobile hydrogens that a query that stands for its tautomers is without, which an exact search counts */
    int mobile = isomorphism->tautomerism != NULL && isomorphism->searchMode == SEARCH_EXACT ? isomorphism->tautomerism->hydrogens : 0;

    bool extend = isomorphism->smarts == NULL && !isomorphism->query->extended && (isomorphism->query->hydrogenAtomCount || mobile) &&
            (molecule_has_multivalent_hydrogen(target) ||
                    (isomorphism->searchMode == SEARCH_EXACT && (
                            (isomorphism->chargeMode == CHARGE_DEFAULT_AS_UNCHARGED && molecule_has_charged_hydrogen(target)) ||
                            (isomorphism->isotopeMode == ISOTOPE_DEFAULT_AS_STANDARD && molecule_has_hydrogen_isotope(target)) ||
                            (isomorphism->radicalMode == RADICAL_DEFAULT_AS_STANDARD && molecule_has_hydrogen_radical(target)))));

    /*
     * An exact search of a query that stands for its tautomers counts the hydrogens of the atoms and does not match
     * them as atoms; a molecule with a hydrogen that has to be matched so has one that no tautomer of the query has.
     */
    if(extend && isomorphism->tautomerism != NULL && isomorphism->searchMode == SEARCH_EXACT)
    {
        (*env)->ReleaseByteArrayElements(env, targetArray, (jbyte *) target, JNI_ABORT);
        return NAN;
    }

    size_t targetsize = molecule_mem_size(target, NULL, extend || isomorphism->query->extended,
            isomorphism->chargeMode != CHARGE_IGNORE, isomorphism->isotopeMode != ISOTOPE_IGNORE, isomorphism->radicalMode != RADICAL_IGNORE,
            isomorphism->stereoMode != STEREO_IGNORE, isomorphism->searchMode == SEARCH_EXACT || isomorphism->query->sgroups != NULL,
            isomorphism->chargeMode == CHARGE_DEFAULT_AS_UNCHARGED, isomorphism->isotopeMode == ISOTOPE_DEFAULT_AS_STANDARD,
            isomorphism->radicalMode == RADICAL_DEFAULT_AS_STANDARD);

    size_t isosize = extend ? vf2state_extended_mem_size(isomorphism->query) : 0;
    size_t molsize = extend ? molecule_extended_mem_size(isomorphism->query) : 0;
    size_t matchsize = vf2state_match_mem_size(target, isomorphism->query->extended || extend);

    if(isomorphism->smarts != NULL)
        matchsize += vf2state_smarts_match_mem_size(isomorphism->smarts, target);

    void *molmemory = malloc(targetsize + isosize + molsize + matchsize);

    if(unlikely(molmemory == NULL))
    {
        (*env)->ReleaseByteArrayElements(env, targetArray, (jbyte *) target, JNI_ABORT);
        throw_out_of_memory_error(env);
        return -INFINITY;
    }

    if(extend)
    {
        Molecule *query = molecule_extend(molmemory + targetsize + isosize, isomorphism->query);

        if(unlikely(query == NULL))
        {
            (*env)->ReleaseByteArrayElements(env, targetArray, (jbyte *) target, JNI_ABORT);
            free(molmemory);
            throw_illegal_molecule_exception(env, "the query molecule has an atom with too many neighbours");
            return -INFINITY;
        }

        /*
         * The atoms and the bonds of the query keep their indexes in the extended query, so its tautomerism holds; its
         * bonds have the orders that the bonds of the query have now.
         */
        Tautomerism *tautomerism = isomorphism->tautomerism;

        uint64_t concrete = isomorphism->concrete;

        isomorphism = vf2state_create(molmemory + targetsize, query, isomorphism->searchMode, isomorphism->chargeMode, isomorphism->isotopeMode, isomorphism->radicalMode, isomorphism->stereoMode);

        if(tautomerism != NULL)
            vf2state_set_tautomerism(isomorphism, tautomerism);

        isomorphism->concrete = concrete;
    }

    Molecule *molecule = molecule_create(molmemory, target, NULL, isomorphism->query->extended,
            isomorphism->chargeMode != CHARGE_IGNORE, isomorphism->isotopeMode != ISOTOPE_IGNORE,
            isomorphism->radicalMode != RADICAL_IGNORE, isomorphism->stereoMode != STEREO_IGNORE,
            isomorphism->searchMode == SEARCH_EXACT || isomorphism->query->sgroups != NULL,
            isomorphism->chargeMode == CHARGE_DEFAULT_AS_UNCHARGED, isomorphism->isotopeMode == ISOTOPE_DEFAULT_AS_STANDARD,
            isomorphism->radicalMode == RADICAL_DEFAULT_AS_STANDARD);

    (*env)->ReleaseByteArrayElements(env, targetArray, (jbyte *) target, JNI_ABORT);

    if(unlikely(molecule == NULL))
    {
        free(molmemory);
        throw_illegal_molecule_exception(env, "a target molecule has an atom with too many neighbours");
        return -INFINITY;
    }

    float score = NAN;

    if(vf2state_match(isomorphism, molecule, molmemory + targetsize + isosize + molsize, limit))
    {
        double heavyAtom = molecule->heavyAtomCount ? isomorphism->query->heavyAtomCount / (double) molecule->heavyAtomCount : 1.0;
        double hydrogenAtom = molecule->hydrogenAtomCount ? (isomorphism->query->hydrogenAtomCount + mobile) / (double) molecule->hydrogenAtomCount : 1.0;
        double heavyBond = molecule->heavyBondCount ? isomorphism->query->heavyBondCount / (double) molecule->heavyBondCount : 1.0;
        double hydrogenBond = molecule->hydrogenBondCount ? (isomorphism->query->hydrogenBondCount + mobile) / (double) molecule->hydrogenBondCount : 1.0;

        score = (8 * heavyAtom + 4 * heavyBond + 2 * hydrogenAtom + 1 * hydrogenBond) / 15;
    }
    else if(QUERY_CANCEL_PENDING())
    {
        jobject exception = (*env)->NewObject(env, queryCancelExceptionClass, queryCancelExceptionConstructor);

        if(!(*env)->ExceptionCheck(env))
            (*env)->Throw(env, exception);

        score = -INFINITY;
    }
    else if(unlikely(isomorphism->counter == 0) || (isomorphism->smarts != NULL && isomorphism->smarts->interrupted))
    {
        jobject exception = (*env)->NewObject(env, iterationLimitExceededExceptionClass, iterationLimitExceededExceptionConstructor);

        if(!(*env)->ExceptionCheck(env))
            (*env)->Throw(env, exception);

        score = -INFINITY;
    }

    free(molmemory);
    return score;
}


static jboolean JNICALL native_is_query_cancelled(JNIEnv *env, jclass clazz)
{
    return QUERY_CANCEL_PENDING() ? JNI_TRUE : JNI_FALSE;
}


void native_isomorphism_init(JNIEnv *env)
{
    if((outOfMemoryErrorClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "java/lang/OutOfMemoryError"))) == NULL)
        goto error;

    if((outOfMemoryErrorConstructor = (*env)->GetMethodID(env, outOfMemoryErrorClass, "<init>", "()V")) == NULL)
        goto error;

    if((iterationLimitExceededExceptionClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "cz/iocb/sachem/molecule/NativeIsomorphism$IterationLimitExceededException"))) == NULL)
        goto error;

    if((iterationLimitExceededExceptionConstructor = (*env)->GetMethodID(env, iterationLimitExceededExceptionClass, "<init>", "()V")) == NULL)
        goto error;

    if((queryCancelExceptionClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "cz/iocb/sachem/molecule/NativeIsomorphism$QueryCancelException"))) == NULL)
        goto error;

    if((queryCancelExceptionConstructor = (*env)->GetMethodID(env, queryCancelExceptionClass, "<init>", "()V")) == NULL)
        goto error;

    if((illegalStateExceptionClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "java/lang/IllegalStateException"))) == NULL)
        goto error;

    if((byteBufferClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "java/nio/ByteBuffer"))) == NULL)
        goto error;

    if((allocateDirectMethod = (*env)->GetStaticMethodID(env, byteBufferClass, "allocateDirect", "(I)Ljava/nio/ByteBuffer;")) == NULL)
        goto error;


    jclass nativeIsomorphismClass = (*env)->FindClass(env, "cz/iocb/sachem/molecule/NativeIsomorphism");

    if(nativeIsomorphismClass == NULL)
        goto error;

    JNINativeMethod methods[] =
    {
        { "create", "([B[Z[B[BIIIII)Ljava/nio/ByteBuffer;", native_isomorphism_create },
        { "match", "(Ljava/nio/ByteBuffer;[BJ)F", native_isomorphism_match },
        { "isQueryCancelled", "()Z", native_is_query_cancelled }
    };

    if((*env)->RegisterNatives(env, nativeIsomorphismClass, methods, 3) != 0)
        goto error;

    return;

error:

    (*env)->DeleteGlobalRef(env, byteBufferClass);
    byteBufferClass = NULL;

    (*env)->DeleteGlobalRef(env, outOfMemoryErrorClass);
    outOfMemoryErrorClass = NULL;

    (*env)->DeleteGlobalRef(env, iterationLimitExceededExceptionClass);
    iterationLimitExceededExceptionClass = NULL;

    (*env)->DeleteGlobalRef(env, queryCancelExceptionClass);
    queryCancelExceptionClass = NULL;

    (*env)->DeleteGlobalRef(env, illegalStateExceptionClass);
    illegalStateExceptionClass = NULL;

    if(!(*env)->ExceptionCheck(env))
    {
        jclass runtimeExceptionClass = (*env)->FindClass(env, "java/lang/RuntimeException");

        if(runtimeExceptionClass)
            (*env)->ThrowNew(env, runtimeExceptionClass, "initialization failed");
    }
}
