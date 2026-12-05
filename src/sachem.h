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


#define PG_MEMCONTEXT_BEGIN(context)    do { MemoryContext old = MemoryContextSwitchTo(context)
#define PG_MEMCONTEXT_END()             MemoryContextSwitchTo(old);} while(0)


static inline void raise_missing_index(VarChar *index)
{
    ereport(ERROR, (errcode(ERRCODE_UNDEFINED_OBJECT), errmsg("index \"%s\" does not exist", text_to_cstring(index))));
}

#endif /* SACHEM_H_ */
