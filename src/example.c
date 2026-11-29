/* Builds a tree of random points and times each kind of search.
   Usage: example <cartesian|spherical> <points> <threads> */

#include "../config.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef TIME_WITH_SYS_TIME
#include <sys/time.h>
#endif
#include <time.h>

#include <kdtree.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Where the points lie and where to search */
struct setup {
    kd_metric metric;
    float min[2], max[2];       /* the box holding all points */
    float box_min[2], box_max[2];       /* the box to search */
    float nn_point[2];          /* the point whose nearest neighbor to find */
    float range_point[2];       /* the center of the range searches */
    float nn_radius;            /* covers the whole box */
    float range_radius;
};

static const struct setup cartesian = {
    KD_CARTESIAN, { 0, 0 }, { 1, 1 }, { 0.25, 0.6 }, { 0.55, 0.7 },
    { 0.25, 0.6 }, { 0.55, 0.7 }, 2, 0.2
};

/* The search box crosses RA = 0, so its RA starts below 0 */
static const struct setup spherical = {
    KD_SPHERICAL, { 0, -M_PI / 2 }, { 2 * M_PI, M_PI / 2 }, { -1.15, -0.5 },
    { 1, 0.5 }, { 1.5, 0.1292 }, { 0, 0.3 }, 4, 1.5
};

#ifdef HAVE_GETTIMEOFDAY
static double
seconds(void)
{
    struct timeval tv;

    gettimeofday(&tv, NULL);
    return tv.tv_sec + tv.tv_usec / 1e6;
}
#else
static double
seconds(void)
{
    return time(NULL);
}
#endif

/* Each point's data is its running number */
static void *
copy_id(void *data)
{
    unsigned long *id = malloc(sizeof *id);

    if (id)
        *id = *(unsigned long *) data;
    return id;
}

/* Writes the hits of res to file name, nearest first if by_max is 0
   and farthest first otherwise. Frees res. */
static void
write_hits(kd_pqueue *res, const char *name, int by_max)
{
    struct kd_hit *hit;
    FILE *f = fopen(name, "w");

    while (by_max ? kd_pqremove_max(res, &hit) : kd_pqremove_min(res, &hit)) {
        if (f)
            fprintf(f, "%f\t%f\t%g\n", hit->location[0], hit->location[1],
                    hit->dist_sq);
        free(hit);
    }
    kd_pqfree(res);
    if (f)
        fclose(f);
    printf("The hits are in %s.\n\n", name);
}

static void
fail(const char *what, kd_status status)
{
    fprintf(stderr, "%s failed: %s\n", what, kd_strerror(status));
    exit(EXIT_FAILURE);
}

int
main(int argc, char **argv)
{
    const struct setup *s;
    struct kd_point *points;
    struct kd_hit nearest;
    unsigned long i, *ids;
    float *coords;
    size_t n, found;
    kd_status status;
    kd_tree *tree;
    kd_pqueue *res;
    double start;
    FILE *f;
    int j, nthreads;

    if (argc != 4 || (strcmp(argv[1], "cartesian") &&
                      strcmp(argv[1], "spherical"))) {
        fprintf(stderr, "Usage: %s <cartesian|spherical> <points> "
                "<threads>\n", argv[0]);
        return EXIT_FAILURE;
    }
    s = strcmp(argv[1], "spherical") ? &cartesian : &spherical;
    n = strtoul(argv[2], NULL, 10);
    if (n == 0) {
        fprintf(stderr, "%s: need at least one point\n", argv[0]);
        return EXIT_FAILURE;
    }
    nthreads = atoi(argv[3]);

#ifndef HAVE_GETTIMEOFDAY
    fprintf(stderr, "Without gettimeofday() the times are only accurate "
            "to a second.\n\n");
#endif

    /* Random points in the box, written to a file */
    points = malloc(n * sizeof *points);
    coords = malloc(2 * n * sizeof *coords);
    ids = malloc(n * sizeof *ids);
    if (!points || !coords || !ids)
        fail("Allocating the points", KD_ENOMEM);
    srand48(11);
    f = fopen("pointlist_test.dat", "w");
    for(i = 0; i < n; i++) {
        for(j = 0; j < 2; j++)
            coords[2 * i + j] = s->min[j] +
                drand48() * (s->max[j] - s->min[j]);
        ids[i] = i;
        points[i].point = coords + 2 * i;
        points[i].data = &ids[i];
        if (f)
            fprintf(f, "%f\t%f\t%lu\n", coords[2 * i], coords[2 * i + 1], i);
    }
    if (f)
        fclose(f);
    printf("The points are in pointlist_test.dat.\n\n");

    start = seconds();
    tree = kd_build(points, n, 2, s->metric, s->min, s->max, copy_id, free,
                    nthreads, &status);
    if (!tree)
        fail("Building the tree", status);
    printf("Built the tree in %.3e seconds.\n\n", seconds() - start);

    /* The tree holds copies of the coordinates and the data */
    free(points);
    free(coords);
    free(ids);

    /* Box search. Its hits come in no particular order. */
    start = seconds();
    if (!(res = kd_box(tree, s->box_min, s->box_max, &status)))
        fail("Box search", status);
    printf("Found %zu points in the box (%.2f, %.2f) to (%.2f, %.2f) in "
           "%.3e seconds.\n", kd_pqsize(res), s->box_min[0], s->box_min[1],
           s->box_max[0], s->box_max[1], seconds() - start);
    write_hits(res, "ort_range_result.dat", 0);

    /* Nearest neighbor */
    start = seconds();
    if (kd_nearest(tree, s->nn_point, s->nn_radius * s->nn_radius,
                   &nearest))
        printf("The nearest neighbor of (%.2f, %.2f) is point %lu at "
               "(%.5f, %.5f), %.5e away, found in %.3e seconds.\n\n",
               s->nn_point[0], s->nn_point[1],
               *(unsigned long *) nearest.data, nearest.location[0],
               nearest.location[1], sqrt(nearest.dist_sq),
               seconds() - start);

    /* Range search, nearest hits first */
    start = seconds();
    if (!(res = kd_range(tree, s->range_point,
                         s->range_radius * s->range_radius, KD_ORDERED,
                         &status)))
        fail("Range search", status);
    found = kd_pqsize(res);
    printf("Found %zu points within %.2f of (%.2f, %.2f) in %.3e "
           "seconds.\n", found, s->range_radius, s->range_point[0],
           s->range_point[1], seconds() - start);
    write_hits(res, "range_result.dat", 0);

    /* The same number of nearest neighbors, farthest first */
    start = seconds();
    if (!(res = kd_qnearest(tree, s->range_point,
                            s->nn_radius * s->nn_radius, found, &status)))
        fail("q-nearest search", status);
    printf("Found the %zu nearest neighbors of (%.2f, %.2f) in %.3e "
           "seconds.\n", kd_pqsize(res), s->range_point[0],
           s->range_point[1], seconds() - start);
    printf("They are the points of range_result.dat in reverse order.\n");
    write_hits(res, "qnearest_result.dat", 1);

    kd_free(tree);
    return EXIT_SUCCESS;
}
