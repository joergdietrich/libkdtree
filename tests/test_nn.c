/* Compares kd_nearest with a brute-force search on a grid of points */

#include "kdtree_test.h"

int
main(int argc, char **argv)
{
    struct test_setup t;
    struct kd_hit hit, naive;
    float p[2], dsq;
    size_t i;
    int ok = 1, first;

    if (!test_setup(&t, argc, argv))
        return EXIT_FAILURE;
    for(first = 1; ok && test_next(&t, p, first); first = 0) {
        naive.location = NULL;
        naive.dist_sq = t.radius_sq;
        for(i = 0; i < t.n; i++) {
            if ((dsq = kd_dist_sq(t.tree, t.points[i].point, p)) <
                naive.dist_sq) {
                naive.location = t.points[i].point;
                naive.dist_sq = dsq;
            }
        }
        if (!kd_nearest(t.tree, p, t.radius_sq, &hit)) {
            fprintf(stderr, "No nearest neighbor found\n");
            ok = 0;
        } else if (!points_eq(hit.location, naive.location) ||
                   fabs(hit.dist_sq - naive.dist_sq) > EPS) {
            fprintf(stderr, "kd-tree: (%.5f, %.5f), dist_sq = %.5f\n",
                    hit.location[0], hit.location[1], hit.dist_sq);
            fprintf(stderr, "naive:   (%.5f, %.5f), dist_sq = %.5f\n",
                    naive.location[0], naive.location[1], naive.dist_sq);
            ok = 0;
        } else if (kd_nearest(t.tree, p, hit.dist_sq, &hit)) {
            /* Only points strictly inside the radius count */
            fprintf(stderr, "Found a point at the radius itself\n");
            ok = 0;
        }
        if (!ok)
            fprintf(stderr, "Nearest neighbor of (%.5f, %.5f)\n", p[0], p[1]);
    }
    test_teardown(&t);
    return ok ? 0 : EXIT_FAILURE;
}
