/* Compares kd_range with a brute-force search on a grid of points */

#include "kdtree_test.h"

#define NTEST 5

int
main(int argc, char **argv)
{
    static const float radii_sq[NTEST] = { 0.05, 0.1, 0.25, 0.5, 1 };
    struct test_setup t;
    struct naive naive = { 0, 0, NULL };
    kd_pqueue *res[2];
    kd_status status;
    float p[2], dsq;
    size_t i;
    int j, ok = 1, first;

    if (!test_setup(&t, argc, argv))
        return EXIT_FAILURE;
    for(first = 1; ok && test_next(&t, p, first); first = 0) {
        for(j = 0; ok && j < NTEST; j++) {
            for(i = 0; ok && i < t.n; i++) {
                dsq = kd_dist_sq(t.tree, t.points[i].point, p);
                if (dsq < radii_sq[j])
                    ok = naive_add(&naive, t.points[i].point, dsq);
            }
            naive_sort(&naive);

            /* Both comparisons run, so both queues are freed */
            res[0] = kd_range(t.tree, p, radii_sq[j], KD_ORDERED, &status);
            res[1] = kd_range(t.tree, p, radii_sq[j], KD_UNORDERED, &status);
            if (!res[0] || !res[1]) {
                fprintf(stderr, "kd_range failed: %s\n", kd_strerror(status));
                kd_pqfree(res[0]);
                kd_pqfree(res[1]);
                ok = 0;
            } else if (!queue_eq_sorted(res[0], &naive, naive.n) +
                       !queue_eq_unsorted(res[1], &naive)) {
                fprintf(stderr, "Range search around (%.5f, %.5f) within "
                        "%g\n", p[0], p[1], radii_sq[j]);
                ok = 0;
            }
            naive.n = 0;
        }
    }
    naive_free(&naive);
    test_teardown(&t);
    return ok ? 0 : EXIT_FAILURE;
}
