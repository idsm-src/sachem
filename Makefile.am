SUBDIRS=lib src java extension
ACLOCAL_AMFLAGS=-I m4


# The regression tests run against a server on which the extension is installed (`make install`), reached through the
# usual environment of a connection (PGHOST, PGPORT, PGUSER): `make installcheck`. The tests create the database
# sachem_regression, which takes a superuser; REGRESS_OPTS passes other options to pg_regress, like --use-existing
# for a database that an ordinary role owns and has created the extension in.
REGRESS = setup substructure similarity modes tautomers smarts scans joins changes configuration cleanup
REGRESS_OPTS =

# The tests of concurrent sessions run by the isolation tester afterwards, in the database sachem_isolation.
ISOLATION = concurrent
ISOLATION_OPTS =

installcheck-local:
	$(MKDIR_P) $(builddir)/tests
	`dirname \`$(PG_CONFIG) --pgxs\``/../test/regress/pg_regress --inputdir=$(srcdir)/tests --outputdir=$(builddir)/tests \
		--bindir=`$(PG_CONFIG) --bindir` --dbname=sachem_regression --load-extension=sachem $(REGRESS_OPTS) $(REGRESS)
	$(MKDIR_P) $(builddir)/tests/isolation
	`dirname \`$(PG_CONFIG) --pgxs\``/../test/isolation/pg_isolation_regress --inputdir=$(srcdir)/tests \
		--outputdir=$(builddir)/tests/isolation --bindir=`$(PG_CONFIG) --bindir` --dbname=sachem_isolation \
		--load-extension=sachem $(ISOLATION_OPTS) $(ISOLATION)

EXTRA_DIST = \
    tests/README \
    tests/data/molecules.tsv.gz \
    tests/data/queries.tsv \
    tests/sql/setup.sql \
    tests/sql/substructure.sql \
    tests/sql/similarity.sql \
    tests/sql/modes.sql \
    tests/sql/tautomers.sql \
    tests/sql/smarts.sql \
    tests/sql/scans.sql \
    tests/sql/joins.sql \
    tests/sql/changes.sql \
    tests/sql/configuration.sql \
    tests/sql/cleanup.sql \
    tests/specs/concurrent.spec \
    tests/expected/setup.out \
    tests/expected/substructure.out \
    tests/expected/similarity.out \
    tests/expected/modes.out \
    tests/expected/tautomers.out \
    tests/expected/smarts.out \
    tests/expected/scans.out \
    tests/expected/joins.out \
    tests/expected/changes.out \
    tests/expected/configuration.out \
    tests/expected/cleanup.out \
    tests/expected/concurrent.out
