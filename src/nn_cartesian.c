/* Nearest-neighbor searches in 3-d Euclidean space */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <kdtree.h>

#define NPOINTS 1000
#define DIM 3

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
    static float coords[NPOINTS][DIM];
    static int ids[NPOINTS];
    struct kd_point points[NPOINTS];
    float min[DIM] = { 0, 0, 0 }, max[DIM] = { 1, 1, 1 };
    float query[DIM] = { 0.5, 0.5, 0.5 };
    struct kd_hit nearest, *hit;
    kd_status status;
    kd_tree *tree;
    kd_pqueue *res;
    int i, j;

    /* Random points in the unit cube, each tagged with an id */
    for(i = 0; i < NPOINTS; i++) {
        for(j = 0; j < DIM; j++)
            coords[i][j] = rand() / (float) RAND_MAX;
        ids[i] = i;
        points[i].point = coords[i];
        points[i].data = &ids[i];
    }

    /* min and max bound all points. One thread builds the tree. */
    tree = kd_build(points, NPOINTS, DIM, KD_CARTESIAN, min, max, copy_id,
                    free, 1, &status);
    if (!tree) {
        fprintf(stderr, "kd_build: %s\n", kd_strerror(status));
        return EXIT_FAILURE;
    }

    /* The squared search radius DIM covers the whole cube, so a
       neighbor is always found */
    if (kd_nearest(tree, query, DIM, &nearest))
        printf("Nearest neighbor: point %d at distance %.4f\n",
               *(int *) nearest.data, sqrt(nearest.dist_sq));

    /* The 5 nearest neighbors come back in a queue */
    if (!(res = kd_qnearest(tree, query, DIM, 5, &status))) {
        fprintf(stderr, "kd_qnearest: %s\n", kd_strerror(status));
        return EXIT_FAILURE;
    }

    /* kd_pqremove_min hands out the hits by increasing distance */
    while (kd_pqremove_min(res, &hit)) {
        printf("  point %d at distance %.4f\n", *(int *) hit->data,
               sqrt(hit->dist_sq));
        free(hit);
    }
    kd_pqfree(res);

    kd_free(tree);
    return EXIT_SUCCESS;
}
