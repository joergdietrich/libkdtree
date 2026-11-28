/* Nearest-neighbor and range searches on the sphere */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <kdtree.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NPOINTS 1000
#define DEG (M_PI / 180)

/* Copies the point's id into the tree */
static void *
copy_id(void *data)
{
    int *id = malloc(sizeof *id);

    if (id)
        *id = *(int *) data;
    return id;
}

int
main(void)
{
    static float coords[NPOINTS][2];
    static int ids[NPOINTS];
    struct kd_point points[NPOINTS];

    /* Longitude (RA) in [0, 2 pi], latitude (Dec) in [-pi/2, pi/2] */
    float min[2] = { 0, -M_PI / 2 }, max[2] = { 2 * M_PI, M_PI / 2 };
    float query[2] = { 120 * DEG, -30 * DEG };
    struct kd_hit nearest;
    kd_status status;
    kd_tree *tree;
    kd_pqueue *res;
    int i;

    /* Random points spread evenly over the sphere */
    for(i = 0; i < NPOINTS; i++) {
        coords[i][0] = 2 * M_PI * rand() / RAND_MAX;
        coords[i][1] = asin(2.0 * rand() / RAND_MAX - 1);
        ids[i] = i;
        points[i].point = coords[i];
        points[i].data = &ids[i];
    }
    tree = kd_build(points, NPOINTS, 2, KD_SPHERICAL, min, max, copy_id,
                    free, 1, &status);
    if (!tree) {
        fprintf(stderr, "kd_build: %s\n", kd_strerror(status));
        return EXIT_FAILURE;
    }

    /* Distances are great-circle angles in radians. No two points are
       more than pi apart, so a squared radius above pi^2 always finds a
       neighbor. */
    if (kd_nearest(tree, query, 4 * M_PI * M_PI, &nearest))
        printf("Nearest neighbor: point %d, %.3f deg away\n",
               *(int *) nearest.data, sqrt(nearest.dist_sq) / DEG);

    /* All points within 10 degrees, in no particular order */
    res = kd_range(tree, query, (10 * DEG) * (10 * DEG), KD_UNORDERED,
                   &status);
    if (!res) {
        fprintf(stderr, "kd_range: %s\n", kd_strerror(status));
        return EXIT_FAILURE;
    }
    printf("%zu points within 10 deg\n", kd_pqsize(res));
    kd_pqfree(res);

    kd_free(tree);
    return EXIT_SUCCESS;
}
