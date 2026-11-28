/* Compares kd_box with a brute-force search on a grid of boxes */

#include "kdtree_test.h"

#define NTEST 5

int
main(int argc, char **argv)
{
    static const float cart[NTEST] = { 0.05, 0.1, 0.25, 0.5, 0.7 };
    static const float sph_ra[NTEST] = { 0.1, M_PI / 4, M_PI / 2, M_PI, M_PI };
    static const float sph_dec[NTEST] = { 0.05, 0.1, 0.25, M_PI / 4, M_PI / 2 };
    struct test_setup t;
    struct naive naive = { 0, 0, NULL };
    const float *dx, *dy;
    float p[2], min[2], max[2];
    kd_pqueue *res;
    kd_status status;
    size_t n;
    int i, j, ok = 1, first;

    if (!test_setup(&t, argc, argv))
        return EXIT_FAILURE;
    dx = t.metric == KD_SPHERICAL ? sph_ra : cart;
    dy = t.metric == KD_SPHERICAL ? sph_dec : cart;
    for(first = 1; ok && test_next(&t, p, first); first = 0) {
        for(i = 0; ok && i < NTEST; i++) {
            for(j = 0; ok && j < NTEST; j++) {
                min[0] = p[0] - dx[i];
                min[1] = p[1] - dy[j];
                max[0] = p[0] + dx[i];
                max[1] = p[1] + dy[j];

                /* A spherical box with min[0] < 0 crosses RA = 0. It
                   ends at RA = 2 pi and at the poles. */
                if (t.metric == KD_SPHERICAL) {
                    if (max[0] > 2 * M_PI)
                        max[0] = 2 * M_PI;
                    if (min[1] < -M_PI / 2)
                        min[1] = -M_PI / 2;
                    if (max[1] > M_PI / 2)
                        max[1] = M_PI / 2;
                }
                for(n = 0; ok && n < t.n; n++) {
                    if (naive_in_box(t.metric, t.points[n].point, min, max))
                        ok = naive_add(&naive, t.points[n].point, -1);
                }
                if ((res = kd_box(t.tree, min, max, &status)) == NULL) {
                    fprintf(stderr, "kd_box failed: %s\n",
                            kd_strerror(status));
                    ok = 0;
                } else if (!queue_eq_unsorted(res, &naive)) {
                    fprintf(stderr, "Box (%.5f, %.5f) (%.5f, %.5f)\n",
                            min[0], min[1], max[0], max[1]);
                    ok = 0;
                }
                naive.n = 0;
            }
        }
    }
    naive_free(&naive);
    test_teardown(&t);
    return ok ? 0 : EXIT_FAILURE;
}
