#include <postgres.h>
#include <fmgr.h>
#include "index.h"


PG_MODULE_MAGIC;


void _PG_init(void)
{
    sachem_index_init();
}
