AM_CPPFLAGS = -W -Wall -I$(top_srcdir)/lib -I$(top_srcdir)/tests

# The unit tests call internal functions, so they link against the
# library's code as separate files. The tests that use only kdtree.h
# link against the installed library. The tests call pthread and libm
# functions themselves.
LDADD = ../lib/libkdtree_core.la -lpthread -lm
PUBLIC_LDADD = ../lib/libkdtree.la -lpthread -lm

# Each search test runs for both metrics through run_search.sh
EXTRA_DIST = run_search.sh \
	test_nn.sh \
	test_qnearest.sh \
	test_range.sh \
	test_box.sh

TESTS = test_kd_sqr \
	test_duplicates \
	test_build_errors \
	test_edge_cases \
	test_kd_sph_dist \
	test_kd_sph_isPointInRect \
	test_kd_sph_isRectInRect \
	test_nn.sh \
	test_qnearest.sh \
	test_range.sh \
	test_box.sh

check_PROGRAMS = test_kd_sqr \
	test_duplicates \
	test_build_errors \
	test_edge_cases \
	test_kd_sph_dist \
	test_kd_sph_isPointInRect \
	test_kd_sph_isRectInRect \
	test_nn \
	test_qnearest \
	test_range \
	test_box

test_kd_sqr_SOURCES = test_kd_sqr.c
test_duplicates_LDADD = $(PUBLIC_LDADD)
test_duplicates_SOURCES = test_duplicates.c
test_build_errors_LDADD = $(PUBLIC_LDADD)
test_build_errors_SOURCES = test_build_errors.c
test_edge_cases_SOURCES = test_edge_cases.c
test_kd_sph_dist_SOURCES = test_kd_sph_dist.c
test_kd_sph_isPointInRect_SOURCES = test_kd_sph_isPointInRect.c
test_kd_sph_isRectInRect_SOURCES = test_kd_sph_isRectInRect.c
test_nn_LDADD = $(PUBLIC_LDADD)
test_nn_SOURCES = test_nn.c test_util.c kdtree_test.h
test_qnearest_LDADD = $(PUBLIC_LDADD)
test_qnearest_SOURCES = test_qnearest.c test_util.c kdtree_test.h
test_range_LDADD = $(PUBLIC_LDADD)
test_range_SOURCES = test_range.c test_util.c kdtree_test.h
test_box_LDADD = $(PUBLIC_LDADD)
test_box_SOURCES = test_box.c test_util.c kdtree_test.h
