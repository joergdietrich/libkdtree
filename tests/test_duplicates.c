#include <stdio.h>
#include <stdlib.h>

#include <kdtree.h>

#define NPOINTS 20000
#define NQUERIES 200

/* Compares nearest-neighbor and range searches with brute force on
   points that share many coordinates. Returns 0 on success. */
static int
check(float (*coords)[2], const char *name, int nthreads)
{
    static struct kd_point points[NPOINTS];
    float min[2] = { 0, 0 }, max[2] = { 1, 1 };
    struct kd_hit nearest;
    kd_tree *tree;
    kd_pqueue *res;
    int i, k, inrange, failed = 0;

    for(i = 0; i < NPOINTS; i++) {
        points[i].point = coords[i];
        points[i].data = NULL;
    }
    if ((tree = kd_build(points, NPOINTS, 2, KD_CARTESIAN, min, max, NULL,
                         NULL, nthreads, NULL)) == NULL) {
        fprintf(stderr, "%s: building the tree failed\n", name);
        return 1;
    }
    for(k = 0; k < NQUERIES && !failed; k++) {
        float q[2] = { drand48(), drand48() };
        float best = 4, radius_sq = 0.01;

        inrange = 0;
        for(i = 0; i < NPOINTS; i++) {
            float d = kd_dist_sq(tree, coords[i], q);

            if (d < best)
                best = d;
            if (d < radius_sq)
                inrange++;
        }
        if (!kd_nearest(tree, q, 4, &nearest) || nearest.dist_sq != best) {
            fprintf(stderr, "%s, %d threads: wrong nearest neighbor\n",
                    name, nthreads);
            failed = 1;
            break;
        }
        if ((res = kd_range(tree, q, radius_sq, KD_UNORDERED, NULL)) == NULL) {
            fprintf(stderr, "%s, %d threads: range search failed\n",
                    name, nthreads);
            failed = 1;
            break;
        }
        if (kd_pqsize(res) != (size_t) inrange) {
            fprintf(stderr, "%s, %d threads: range search found %zu of %d\n",
                    name, nthreads, kd_pqsize(res), inrange);
            failed = 1;
        }
        kd_pqfree(res);
    }
    kd_free(tree);
    return failed;
}

int
main()
{
    static float grid[NPOINTS][2], same[NPOINTS][2];
    int i, nthreads;

    srand48(5);
    for(i = 0; i < NPOINTS; i++) {
        /* 10 x 10 grid, about 200 points per grid node */
        grid[i][0] = (int) (drand48() * 10) / 10.;
        grid[i][1] = (int) (drand48() * 10) / 10.;
        same[i][0] = same[i][1] = 0.5;
    }
    for(nthreads = 1; nthreads <= 4; nthreads *= 4) {
        if (check(grid, "grid", nthreads) || check(same, "identical",
                                                   nthreads))
            exit(EXIT_FAILURE);
    }
    return 0;
}
