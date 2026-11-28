#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <kdtree_internal.h>

#ifndef M_PI
#define M_PI           3.14159265358979323846  /* pi */
#endif

#define NITEMS 100
#define NPOINTS 200

#define CHECK(cond, ...)                        \
    do {                                        \
        if (!(cond)) {                          \
            fprintf(stderr, __VA_ARGS__);       \
            fputc('\n', stderr);                \
            exit(EXIT_FAILURE);                 \
        }                                       \
    } while (0)

/* Returns a queue made for 0 hits, which must grow to hold the NITEMS
   hits inserted in scrambled order. Each growth must at least double
   the queue. */
static kd_pqueue *
fill_queue(int ordered)
{
    kd_pqueue *q;
    struct kd_hit *hit;
    size_t avail;
    int i;

    CHECK((q = kd_pqinit(0, ordered)) != NULL, "kd_pqinit failed");
    for(i = 0; i < NITEMS; i++) {
        CHECK((hit = malloc(sizeof *hit)) != NULL, "Out of memory");
        hit->location = NULL;
        hit->data = NULL;
        hit->dist_sq = (i * 37) % NITEMS;
        avail = q->avail;
        CHECK(kd_pqinsert(q, hit), "Insert %d failed", i);
        CHECK(q->avail == avail || q->avail >= 2 * avail,
              "Queue grew from %zu to only %zu slots", avail, q->avail);
    }
    CHECK(kd_pqsize(q) == NITEMS, "Queue holds %zu hits", kd_pqsize(q));
    return q;
}

static void
check_queues(void)
{
    kd_pqueue *q;
    struct kd_hit *hit, *peek;
    float last;
    int i, seen[NITEMS] = { 0 };

    /* An ordered queue drains by distance */
    q = fill_queue(KD_ORDERED);
    last = -1;
    for(i = 0; i < NITEMS; i++) {
        CHECK(kd_pqpeek_min(q, &peek), "Peek failed at hit %d", i);
        CHECK(kd_pqremove_min(q, &hit) && hit == peek && hit->dist_sq >= last,
              "Queue out of order at hit %d", i);
        last = hit->dist_sq;
        free(hit);
    }
    CHECK(!kd_pqremove_min(q, &hit) && !kd_pqpeek_max(q, &hit),
          "Drained queue not empty");
    kd_pqfree(q);

    /* An unordered queue hands out every hit once */
    q = fill_queue(KD_UNORDERED);
    for(i = 0; i < NITEMS; i++) {
        CHECK(kd_pqpeek_max(q, &peek), "Peek failed at hit %d", i);
        CHECK(kd_pqremove_max(q, &hit) && hit == peek,
              "Unordered queue lost hit %d", i);
        seen[(int) hit->dist_sq]++;
        free(hit);
    }
    for(i = 0; i < NITEMS; i++)
        CHECK(seen[i] == 1, "Hit %d came out %d times", i, seen[i]);
    kd_pqfree(q);

    /* kd_pqfree frees the hits still in a partly drained queue */
    q = fill_queue(KD_ORDERED);
    for(i = 0; i < NITEMS / 2; i++) {
        kd_pqremove_max(q, &hit);
        free(hit);
    }
    kd_pqfree(q);
    kd_pqfree(NULL);
    CHECK(kd_pqsize(NULL) == 0, "A NULL queue has hits");
}

/* Asking a tree of NPOINTS points for SIZE_MAX nearest neighbors
   returns all of them, and asking for 0 returns none. A NaN point or
   radius finds nothing. */
static void
check_q_limits(kd_metric metric)
{
    static struct kd_point points[NPOINTS];
    static float coords[NPOINTS][2];
    float min[2] = { 0, -M_PI / 2 }, max[2] = { 2 * M_PI, M_PI / 2 };
    float p[2] = { 1, 0 }, nan_p[2] = { NAN, 0 };
    struct kd_hit hit;
    kd_tree *tree;
    kd_pqueue *res;
    int i;

    srand48(7);
    for(i = 0; i < NPOINTS; i++) {
        coords[i][0] = min[0] + drand48() * (max[0] - min[0]);
        coords[i][1] = min[1] + drand48() * (max[1] - min[1]);
        points[i].point = coords[i];
        points[i].data = NULL;
    }
    CHECK((tree = kd_build(points, NPOINTS, 2, metric, min, max, NULL, NULL,
                           1, NULL)) != NULL, "Building the tree failed");
    CHECK(kd_tree_size(tree) == NPOINTS && kd_tree_dim(tree) == 2 &&
          kd_tree_metric(tree) == metric, "Wrong tree accessors");

    res = kd_qnearest(tree, p, 100, SIZE_MAX, NULL);
    CHECK(res && kd_pqsize(res) == NPOINTS,
          "q-nearest search for SIZE_MAX points found %zu", kd_pqsize(res));
    kd_pqfree(res);

    res = kd_qnearest(tree, p, 100, 0, NULL);
    CHECK(res && kd_pqsize(res) == 0, "q-nearest search for 0 points");
    kd_pqfree(res);

    CHECK(!kd_nearest(tree, nan_p, 100, &hit) &&
          !kd_nearest(tree, p, NAN, &hit), "Nearest neighbor found for NaN");
    res = kd_qnearest(tree, nan_p, 100, 10, NULL);
    CHECK(res && kd_pqsize(res) == 0, "q-nearest search found NaN point");
    kd_pqfree(res);
    res = kd_qnearest(tree, p, NAN, 10, NULL);
    CHECK(res && kd_pqsize(res) == 0, "q-nearest search found NaN radius");
    kd_pqfree(res);
    res = kd_range(tree, nan_p, 100, KD_ORDERED, NULL);
    CHECK(res && kd_pqsize(res) == 0, "Range search found NaN point");
    kd_pqfree(res);
    res = kd_range(tree, p, NAN, KD_UNORDERED, NULL);
    CHECK(res && kd_pqsize(res) == 0, "Range search found NaN radius");
    kd_pqfree(res);
    kd_free(tree);
}

/* A tree of one point is a single leaf */
static void
check_single_point(void)
{
    float coords[2] = { 0.5, 0.5 }, p[2] = { 0.6, 0.5 };
    float min[2] = { 0, 0 }, max[2] = { 1, 1 };
    float bmin[2] = { 0.4, 0.4 }, bmax[2] = { 0.6, 0.6 };
    struct kd_point point = { coords, NULL };
    struct kd_hit hit;
    kd_tree *tree;
    kd_pqueue *res;

    CHECK((tree = kd_build(&point, 1, 2, KD_CARTESIAN, min, max, NULL, NULL,
                           1, NULL)) != NULL, "One-point tree failed");
    CHECK(kd_nearest(tree, p, 1, &hit) && fabs(hit.dist_sq - 0.01) < 1e-6,
          "One-point nearest neighbor not found");
    CHECK(!kd_nearest(tree, p, 0.001, &hit),
          "Nearest neighbor found outside the radius");
    res = kd_range(tree, p, 1, KD_ORDERED, NULL);
    CHECK(res && kd_pqsize(res) == 1, "One-point range search");
    kd_pqfree(res);
    res = kd_box(tree, bmin, bmax, NULL);
    CHECK(res && kd_pqsize(res) == 1, "One-point box search");
    kd_pqfree(res);
    kd_free(tree);
}

int
main()
{
    float coords[2] = { 0.5, 0.5 };
    float min[2] = { 0, 0 }, max[2] = { 1, 1 };
    struct kd_point point = { coords, NULL };
    struct kd_hit hit;
    kd_status status;

    /* A tree needs at least one point */
    CHECK(!kd_build(&point, 0, 2, KD_CARTESIAN, min, max, NULL, NULL, 1,
                    &status) && status == KD_ENOPOINTS,
          "Tree built from zero points");
    CHECK(!kd_build(NULL, 1, 2, KD_SPHERICAL, min, max, NULL, NULL, 1,
                    &status) && status == KD_ENOPOINTS,
          "Tree built from no point array");
    CHECK(!kd_build(&point, 1, 0, KD_CARTESIAN, min, max, NULL, NULL, 1,
                    &status) && status == KD_EDIM, "Tree built with dim 0");
    CHECK(!kd_build(&point, 1, 2, (kd_metric) 7, min, max, NULL, NULL, 1,
                    &status) && status == KD_EINVAL,
          "Tree built with an unknown metric");

    /* Accessors and kd_dist_sq accept NULL */
    CHECK(kd_tree_size(NULL) == 0 && kd_tree_dim(NULL) == 0 &&
          kd_tree_metric(NULL) == KD_CARTESIAN, "Accessors fail on NULL");
    CHECK(kd_dist_sq(NULL, coords, coords) == -1,
          "kd_dist_sq without a tree");

    /* Searches reject a missing tree or point */
    CHECK(!kd_nearest(NULL, coords, 1, &hit), "kd_nearest without a tree");
    CHECK(!kd_qnearest(NULL, coords, 1, 1, &status) && status == KD_EINVAL,
          "kd_qnearest without a tree");
    CHECK(!kd_range(NULL, coords, 1, KD_ORDERED, &status) &&
          status == KD_EINVAL, "kd_range without a tree");
    CHECK(!kd_box(NULL, min, max, &status) && status == KD_EINVAL,
          "kd_box without a tree");
    kd_free(NULL);

    check_queues();
    check_q_limits(KD_CARTESIAN);
    check_q_limits(KD_SPHERICAL);
    check_single_point();
    return 0;
}
