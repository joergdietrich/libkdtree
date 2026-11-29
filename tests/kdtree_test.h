#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <kdtree.h>

#ifndef M_PI
#define M_PI           3.14159265358979323846  /* pi */
#endif

#define EPS 1e-7

/* Random points in a box, a tree of them, and a grid of query points
   over the box. Cartesian points fill the unit square, spherical ones
   the whole sphere. */
struct test_setup {
    kd_metric metric;
    const char *name;           /* "cartesian" or "spherical" */
    struct kd_point *points;
    float *coords;
    size_t n;
    int threads;
    float min[2], max[2];
    float step;                 /* grid spacing */
    float radius_sq;            /* a squared radius that covers the box */
    kd_tree *tree;
};

/* Parses <cartesian|spherical> <points> <threads> and builds the
   tree. Returns 0 after printing the reason on failure. */
int test_setup(struct test_setup *t, int argc, char **argv);
void test_teardown(struct test_setup *t);

/* Moves to the next grid point. Returns 0 past the last one. */
int test_next(const struct test_setup *t, float *p, int first);

/* Hits found by brute force, without a tree */
struct naive {
    size_t n, avail;
    struct kd_hit *hits;
};

int naive_add(struct naive *h, const float *location, float dist_sq);
void naive_free(struct naive *h);
int naive_in_box(kd_metric metric, const float *x, const float *min,
                 const float *max);

/* Compares a queue from a search with the first limit naive hits,
   which are sorted by distance. The queue must hand them out by
   distance. Frees the queue and reorders the naive hits. */
int queue_eq_sorted(kd_pqueue *q, struct naive *h, size_t limit);

/* Compares a queue with the naive hits in any order. Frees the queue
   and reorders the naive hits. */
int queue_eq_unsorted(kd_pqueue *q, struct naive *h);

void naive_sort(struct naive *h);
int points_eq(const float *a, const float *b);
