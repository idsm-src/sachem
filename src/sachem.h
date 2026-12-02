#ifndef SACHEM_H_
#define SACHEM_H_

#include <postgres.h>
#include <access/htup.h>
#include <access/tupdesc.h>
#include <executor/spi.h>
#include <fmgr.h>
#include <utils/builtins.h>
#include <utils/memutils.h>
#include <miscadmin.h>
#include <stdio.h>
#include <string.h>
#include <sys/stat.h>


#if PG_VERSION_NUM < 100000
#define likely(x)       __builtin_expect(!!(x), 1)
#define unlikely(x)     __builtin_expect(!!(x), 0)
#define shm_toc_lookup_key(toc,key) shm_toc_lookup((toc),(key))
#elif PG_VERSION_NUM < 110000
#define CreateParallelContextForExternalFunction(contex,library,function) CreateParallelContext((contex),(library),(function))
#define shm_toc_lookup_key(toc,key) shm_toc_lookup((toc),(key),false)
#else
#define CreateParallelContextForExternalFunction(contex,library,function) CreateParallelContext((contex),(library),(function),false)
#define shm_toc_lookup_key(toc,key) shm_toc_lookup((toc),(key),false)
#endif

#define PG_MEMCONTEXT_BEGIN(context)    do { MemoryContext old = MemoryContextSwitchTo(context)
#define PG_MEMCONTEXT_END()             MemoryContextSwitchTo(old);} while(0)


static inline Datum SPI_get_value(HeapTuple row, TupleDesc rowdesc, int colnumber)
{
    bool isNullFlag;

    Datum result = SPI_getbinval(row, rowdesc, colnumber, &isNullFlag);

    if(unlikely(SPI_result == SPI_ERROR_NOATTRIBUTE || isNullFlag))
        elog(ERROR, "%s: SPI_getbinval() failed", __func__);

    return result;
}


static inline char *get_index_path(const char *indexName, int indexNumber);


static inline bool directory_exists(const char *path)
{
    struct stat info;

    return stat(path, &info) == 0 && S_ISDIR(info.st_mode);
}


/*
 * The search functions run with the privileges and the search_path of their caller, so the query reading the
 * configuration of an index qualifies all its functions and operators: a caller substituting them in a schema of its
 * own could otherwise get around the check that it may read the indexed table, the only thing that keeps it from the
 * structures of a table it cannot read.
 */
#define INDEX_CONFIG_QUERY "select version, threads, " \
        "pg_catalog.has_table_privilege(pg_catalog.format('%I.%I', schema_name, table_name), 'SELECT') " \
        "from sachem.configuration where index_name operator(pg_catalog.=) $1"


typedef struct
{
    int32 version;
    int32 threads;
}
IndexConfig;


/*
 * Reads the configuration of the index of a name. Returns false when the configuration has no index of that name, which
 * may then be the name of an index of the access method.
 */
static inline bool find_index_config(SPIPlanPtr plan, VarChar *index, IndexConfig *result)
{
    if(unlikely(SPI_connect() != SPI_OK_CONNECT))
        elog(ERROR, "%s: SPI_connect() failed", __func__);

    if(unlikely(SPI_execute_plan(plan, (Datum[]) { PointerGetDatum(index) }, NULL, true, 0) != SPI_OK_SELECT))
        elog(ERROR, "%s: SPI_execute_plan() failed", __func__);

    if(SPI_processed == 0)
    {
        SPI_finish();
        return false;
    }

    if(unlikely(SPI_processed != 1 || SPI_tuptable == NULL || SPI_tuptable->tupdesc->natts != 3))
        elog(ERROR, "%s: SPI_execute_plan() failed", __func__);

    IndexConfig config;
    config.version = DatumGetInt32(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 1));
    config.threads = DatumGetInt32(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 2));
    bool readable = DatumGetBool(SPI_get_value(SPI_tuptable->vals[0], SPI_tuptable->tupdesc, 3));

    SPI_finish();

    if(unlikely(!readable))
        ereport(ERROR, (errcode(ERRCODE_INSUFFICIENT_PRIVILEGE), errmsg("permission denied for the table of index \"%s\"", text_to_cstring(index))));

    if(config.version == 0)
        elog(ERROR, "index has not been synced yet");

    if(unlikely(!directory_exists(get_index_path(text_to_cstring(index), config.version))))
        ereport(ERROR, (errcode(ERRCODE_UNDEFINED_FILE), errmsg("the files of index \"%s\" are missing", text_to_cstring(index)),
                errhint("A database restored from a dump has no files of its indexes, and sachem.cleanup removes the old versions "
                        "of an index that a long statement may still read; sachem.sync_data builds a missing index anew.")));

    *result = config;

    return true;
}


static inline void raise_missing_index(VarChar *index)
{
    ereport(ERROR, (errcode(ERRCODE_UNDEFINED_OBJECT), errmsg("index \"%s\" does not exist", text_to_cstring(index))));
}


static inline void make_directory(const char *path)
{
    if(unlikely(mkdir(path, S_IRUSR | S_IWUSR | S_IXUSR) == -1 && errno != EEXIST))
        elog(ERROR, "%s: mkdir() failed", __func__);
}


/*
 * The files of the indexes of a database lie in a directory named by the OID of the database: its name could lead out
 * of the data directory ("..", "/") and changes with ALTER DATABASE RENAME. The directories named by the OIDs have a
 * root of their own, as a database of a numeric name would meet another one in the root of the directories named by
 * the names, which the earlier versions used: the directory of the database there is moved on its first use, unless
 * its name could lead elsewhere.
 */
static inline char *get_database_path(void)
{
    static char *databasePath = NULL;

    if(likely(databasePath != NULL))
        return databasePath;

    char *path = MemoryContextStrdup(TopMemoryContext, psprintf("%s/sachem_indexes/%u", DataDir, MyDatabaseId));

    if(!directory_exists(path))
    {
        Name database = DatumGetName(DirectFunctionCall1(current_database, 0));
        const char *name = NameStr(*database);

        if(strchr(name, '/') == NULL && strcmp(name, ".") != 0 && strcmp(name, "..") != 0)
        {
            char *oldPath = psprintf("%s/sachem/%s", DataDir, name);

            if(directory_exists(oldPath))
            {
                make_directory(psprintf("%s/sachem_indexes", DataDir));

                if(rename(oldPath, path) != 0 && errno != ENOENT && errno != EEXIST && errno != ENOTEMPTY)
                    elog(ERROR, "%s: rename() failed", __func__);

                elog(NOTICE, "the indexes of the database were moved to '%s'", path);
            }
        }
    }

    databasePath = path;

    return databasePath;
}


static inline void create_base_directory(char *indexName)
{
    char *databasePath = get_database_path();

    make_directory(psprintf("%s/sachem_indexes", DataDir));
    make_directory(databasePath);
    make_directory(psprintf("%s/%s", databasePath, indexName));
}


static inline bool is_index_name(const char *name)
{
    return !strncmp(name, "lucene-", 7);
}


static inline char *get_index_name(int indexNumber)
{
    return psprintf("lucene-%i", indexNumber);
}


static inline char *get_index_path(const char *indexName, int indexNumber)
{
    return psprintf("%s/%s/lucene-%i", get_database_path(), indexName, indexNumber);
}


static inline char *get_base_path(const char *indexName)
{
    return psprintf("%s/%s", get_database_path(), indexName);
}

#endif /* SACHEM_H_ */
