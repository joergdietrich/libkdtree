/* Compares kd_qnearest with a brute-force search on a grid of points */

#include "kdtree_test.h"

#define NTEST 6

int
main(int argc, char **argv)
{
    static const size_t qs[NTEST] = { 1, 5, 10, 20, 50, 100 };
    static const float radii_sq[2] = { 0.01, 4 * M_PI * M_PI };
    struct test_setup t;
    struct naive naive = { 0, 0, NULL };
    kd_pqueue *res;
    kd_status status;
    float p[2], dsq;
    size_t i;
    int j, k, ok = 1, first;

    if (!test_setup(&t, argc, argv))
        return EXIT_FAILURE;
    for(first = 1; ok && test_next(&t, p, first); first = 0) {
        for(k = 0; ok && k < 2; k++) {
            for(i = 0; ok && i < t.n; i++) {
                dsq = kd_dist_sq(t.tree, t.points[i].point, p);
                if (dsq < radii_sq[k])
                    ok = naive_add(&naive, t.points[i].point, dsq);
            }
            for(j = 0; ok && j < NTEST; j++) {
                naive_sort(&naive);
                if ((res = kd_qnearest(t.tree, p, radii_sq[k], qs[j],
                                       &status)) == NULL) {
                    fprintf(stderr, "kd_qnearest failed: %s\n",
                            kd_strerror(status));
                    ok = 0;
                } else if (!queue_eq_sorted(res, &naive, qs[j])) {
                    fprintf(stderr, "%zu nearest neighbors of (%.5f, %.5f) "
                            "within %g\n", qs[j], p[0], p[1], radii_sq[k]);
                    ok = 0;
                }
            }
            naive.n = 0;
        }
    }
    naive_free(&naive);
    test_teardown(&t);
    return ok ? 0 : EXIT_FAILURE;
}
