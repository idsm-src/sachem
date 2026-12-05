#include <postgres.h>
#include <pthread.h>
#include <miscadmin.h>
#include <libpq/pqsignal.h>
#include <tcop/tcopprot.h>
#include "java.h"
#include "inchi.h"
#include "isomorphism.h"
#include "storage.h"


JavaVM* jvm = NULL;
JNIEnv* env = NULL;

static bool initialised = false;
static pthread_t mainThread;
static jclass exceptionClass = NULL;
static jmethodID toStringMethod = NULL;


/*
 * Since PostgreSQL 19, a signal handler takes the information about the sender of the signal as well.
 */
#if PG_VERSION_NUM >= 190000
#define PG_SIGNAL_HANDLER_ARGS postgres_signal_arg, pg_siginfo
#else
#define PG_SIGNAL_HANDLER_ARGS postgres_signal_arg
#endif


static void java_statement_cancel_handler(SIGNAL_ARGS)
{
    if(pthread_self() == mainThread)
        StatementCancelHandler(PG_SIGNAL_HANDLER_ARGS);
    else
        pthread_kill(mainThread, postgres_signal_arg);
}


static void java_die_handler(SIGNAL_ARGS)
{
    if(pthread_self() == mainThread)
        die(PG_SIGNAL_HANDLER_ARGS);
    else
        pthread_kill(mainThread, postgres_signal_arg);
}


static void java_quick_die_handler(SIGNAL_ARGS)
{
    if(pthread_self() == mainThread)
        quickdie(PG_SIGNAL_HANDLER_ARGS);
    else
        pthread_kill(mainThread, postgres_signal_arg);
}


void java_init(void)
{
    if(likely(initialised))
        return;

    if(jvm == NULL || env == NULL)
    {
        JavaVMInitArgs args = (JavaVMInitArgs) {
            .version = JNI_VERSION_10,
            .nOptions = 4,
            .options = (JavaVMOption []) {
                (JavaVMOption) { .optionString = "-Xrs" },
                (JavaVMOption) { .optionString = "--enable-native-access=ALL-UNNAMED" },
                (JavaVMOption) { .optionString = "--add-modules=jdk.incubator.vector" },
                (JavaVMOption) { .optionString = "-Djava.class.path="
                        JARDIR "/sachem.jar:"
                        JARDIR "/beam-core-1.4.jar:"
                        JARDIR "/cdk-atomtype-2.14.1.jar:"
                        JARDIR "/cdk-core-2.14.1.jar:"
                        JARDIR "/cdk-ctab-2.14.1.jar:"
                        JARDIR "/cdk-interfaces-2.14.1.jar:"
                        JARDIR "/cdk-ioformats-2.14.1.jar:"
                        JARDIR "/cdk-isomorphism-2.14.1.jar:"
                        JARDIR "/cdk-silent-2.14.1.jar:"
                        JARDIR "/cdk-smarts-2.14.1.jar:"
                        JARDIR "/cdk-smiles-2.14.1.jar:"
                        JARDIR "/cdk-standard-2.14.1.jar:"
                        JARDIR "/cdk-valencycheck-2.14.1.jar:"
                        JARDIR "/lucene-core-10.6.0.jar:"
                        JARDIR "/vecmath-1.5.2.jar" }},
            .ignoreUnrecognized = JNI_FALSE
        };

        /*
         * With -Xrs, the JVM neither installs handlers for SIGHUP, SIGINT, SIGTERM and SIGQUIT nor changes their masks,
         * so the handlers of PostgreSQL stay in place; otherwise the JVM would exit the backend on SIGHUP, i.e. on every
         * reload of the configuration. The handlers forwarding a signal received by a JVM thread to the main thread are
         * installed before the JVM starts, so that no request is lost meanwhile.
         */
        mainThread = pthread_self();
        pqsignal(SIGINT,  java_statement_cancel_handler);
        pqsignal(SIGTERM, java_die_handler);
        pqsignal(SIGQUIT, java_quick_die_handler);

        JNI_CreateJavaVM(&(jvm), (void **) &(env), &args);

        if(jvm == NULL || env == NULL)
            elog(ERROR, "cannot initialize JVM");

        /* the query is cancelled now if it was cancelled while the JVM started */
        CHECK_FOR_INTERRUPTS();
    }

    exceptionClass = (jclass) (*env)->NewGlobalRef(env, (*env)->FindClass(env, "java/lang/Throwable"));
    java_check_exception(__func__);

    toStringMethod = (*env)->GetMethodID(env, exceptionClass, "toString", "()Ljava/lang/String;");
    java_check_exception(__func__);

    native_isomorphism_init(env);
    java_check_exception(__func__);

    inchi_init(env);
    java_check_exception(__func__);

    storage_init(env);
    java_check_exception(__func__);

    initialised = true;
}


void java_check_exception(const char *str)
{
    jthrowable exception = (*env)->ExceptionOccurred(env);

    if(exception == NULL)
    {
        /* a failure of the database met while the JVM read or wrote the pages of an index is reported as it is */
        storage_check_failure();
        return;
    }

    /*
     * The abort of a search by a request to cancel the query or to end the backend is not worth a stack trace, and
     * neither is a failure of the database, which is reported as it is.
     */
    if(!QUERY_CANCEL_PENDING() && !storage_failed())
        (*env)->ExceptionDescribe(env);

    (*env)->ExceptionClear(env);
    char *error = "unknown jvm error";

    if(toStringMethod != NULL)
    {
        jstring message = (jstring)(*env)->CallObjectMethod(env, exception, toStringMethod);

        const char *mstr = message != NULL && !(*env)->ExceptionCheck(env) ? (*env)->GetStringUTFChars(env, message, NULL) : NULL;

        if(mstr != NULL)
        {
            error = pstrdup(mstr);
            (*env)->ReleaseStringUTFChars(env, message, mstr);
        }

        /* an exception thrown while the message is retrieved must not stay pending for a later call */
        (*env)->ExceptionClear(env);

        JavaDeleteRef(message);
    }

    JavaDeleteRef(exception);

    storage_check_failure();

    /* a request to cancel the query or to end the backend, which aborts a search, is reported by PostgreSQL itself */
    CHECK_FOR_INTERRUPTS();

    elog(ERROR, "%s: java error: %s", str, error);
}


static void __attribute__ ((destructor)) java_finish(void)
{
    if(jvm != NULL)
        (*jvm)->DestroyJavaVM(jvm);
}
