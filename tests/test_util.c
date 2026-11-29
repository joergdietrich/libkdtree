#include <math.h>
#include <string.h>

#include "kdtree_test.h"

int
test_setup(struct test_setup *t, int argc, char **argv)
{
    kd_status status;
    size_t i;

    if (argc != 4) {
        fprintf(stderr, "Usage: %s <cartesian|spherical> <points> <threads>\n",
                argv[0]);
        return 0;
    }
    memset(t, 0, sizeof *t);
    t->name = argv[1];
    if (strcmp(argv[1], "cartesian") == 0) {
        t->metric = KD_CARTESIAN;
        t->min[0] = t->min[1] = 0;
        t->max[0] = t->max[1] = 1;
        t->step = 0.1;
        t->radius_sq = 2;
    } else if (strcmp(argv[1], "spherical") == 0) {
        t->metric = KD_SPHERICAL;
        t->min[0] = 0;
        t->min[1] = -M_PI / 2;
        t->max[0] = 2 * M_PI;
        t->max[1] = M_PI / 2;
        t->step = 0.5;
        t->radius_sq = 4 * M_PI * M_PI;
    } else {
        fprintf(stderr, "Unknown metric %s\n", argv[1]);
        return 0;
    }
    t->n = strtoul(argv[2], NULL, 10);
    t->threads = atoi(argv[3]);

    t->points = malloc(t->n * sizeof *t->points);
    t->coords = malloc(2 * t->n * sizeof *t->coords);
    if (!t->points || !t->coords) {
        fprintf(stderr, "Out of memory\n");
        test_teardown(t);
        return 0;
    }
    srand48(11);
    for(i = 0; i < t->n; i++) {
        t->coords[2 * i] = t->min[0] + drand48() * (t->max[0] - t->min[0]);
        t->coords[2 * i + 1] = t->min[1] +
            drand48() * (t->max[1] - t->min[1]);
        t->points[i].point = t->coords + 2 * i;
        t->points[i].data = NULL;
    }
    if ((t->tree = kd_build(t->points, t->n, 2, t->metric, t->min, t->max,
                            NULL, NULL, t->threads, &status)) == NULL) {
        fprintf(stderr, "Building the tree failed: %s\n",
                kd_strerror(status));
        test_teardown(t);
        return 0;
    }
    return 1;
}

void
test_teardown(struct test_setup *t)
{
    kd_free(t->tree);
    free(t->points);
    free(t->coords);
}

int
test_next(const struct test_setup *t, float *p, int first)
{
    if (first) {
        p[0] = t->min[0];
        p[1] = t->min[1];
        return 1;
    }
    if ((p[1] += t->step) < t->max[1])
        return 1;
    p[1] = t->min[1];
    return (p[0] += t->step) < t->max[0];
}

int
naive_add(struct naive *h, const float *location, float dist_sq)
{
    struct kd_hit *tmp;

    if (h->n == h->avail) {
        h->avail = h->avail ? 2 * h->avail : 64;
        if ((tmp = realloc(h->hits, h->avail * sizeof *tmp)) == NULL) {
            fprintf(stderr, "Out of memory\n");
            return 0;
        }
        h->hits = tmp;
    }
    h->hits[h->n].location = location;
    h->hits[h->n].data = NULL;
    h->hits[h->n].dist_sq = dist_sq;
    h->n++;
    return 1;
}

void
naive_free(struct naive *h)
{
    free(h->hits);
    h->hits = NULL;
    h->n = h->avail = 0;
}

/* A box with min[0] < 0 crosses RA = 0, and RA above pi counts as
   negative in it */
int
naive_in_box(kd_metric metric, const float *x, const float *min,
             const float *max)
{
    double ra = x[0];

    if (x[1] < min[1] || x[1] > max[1])
        return 0;
    if (metric == KD_SPHERICAL && min[0] < 0 && ra > M_PI)
        ra -= 2 * M_PI;
    return ra >= min[0] && ra <= max[0];
}

static int
_byDistance(const void *a, const void *b)
{
    const struct kd_hit *x = a, *y = b;

    return (x->dist_sq > y->dist_sq) - (x->dist_sq < y->dist_sq);
}

static int
_byLocation(const void *a, const void *b)
{
    const struct kd_hit *x = a, *y = b;
    int i;

    for(i = 0; i < 2; i++) {
        if (x->location[i] != y->location[i])
            return x->location[i] < y->location[i] ? -1 : 1;
    }
    return 0;
}

/* qsort needs a non-NULL array even for no hits */
void
naive_sort(struct naive *h)
{
    if (h->n)
        qsort(h->hits, h->n, sizeof *h->hits, _byDistance);
}

int
points_eq(const float *a, const float *b)
{
    return fabs(a[0] - b[0]) <= EPS && fabs(a[1] - b[1]) <= EPS;
}

static int
_hit_eq(const struct kd_hit *a, const struct kd_hit *b)
{
    if (points_eq(a->location, b->location) &&
        fabs(a->dist_sq - b->dist_sq) <= EPS)
        return 1;
    fprintf(stderr, "Hits differ: (%.5f, %.5f) dist_sq %.5f and "
            "(%.5f, %.5f) dist_sq %.5f\n", a->location[0], a->location[1],
            a->dist_sq, b->location[0], b->location[1], b->dist_sq);
    return 0;
}

/* Moves the hits of q into got, nearest first, and frees q */
static int
_drain(kd_pqueue *q, struct naive *got)
{
    struct kd_hit *hit;
    int ok = 1;

    while (kd_pqremove_min(q, &hit)) {
        ok = ok && naive_add(got, hit->location, hit->dist_sq);
        free(hit);
    }
    kd_pqfree(q);
    return ok;
}

/* Compares the first n hits of a and b in any order */
static int
_sameHits(struct naive *a, struct naive *b, size_t n)
{
    size_t i;

    if (n == 0)
        return 1;
    qsort(a->hits, n, sizeof *a->hits, _byLocation);
    qsort(b->hits, n, sizeof *b->hits, _byLocation);
    for(i = 0; i < n; i++) {
        if (!_hit_eq(&a->hits[i], &b->hits[i]))
            return 0;
    }
    return 1;
}

/* Points at equal distances may come out in either order, so the
   distances are compared in order and the hits as a set */
int
queue_eq_sorted(kd_pqueue *q, struct naive *h, size_t limit)
{
    struct naive got = { 0, 0, NULL };
    size_t i, n = h->n < limit ? h->n : limit;
    int eq = _drain(q, &got);

    if (eq && got.n != n) {
        fprintf(stderr, "Queue has %zu hits instead of %zu\n", got.n, n);
        eq = 0;
    }
    for(i = 0; eq && i < n; i++) {
        if (fabs(got.hits[i].dist_sq - h->hits[i].dist_sq) > EPS) {
            fprintf(stderr, "Hit %zu has dist_sq %.5f instead of %.5f\n",
                    i, got.hits[i].dist_sq, h->hits[i].dist_sq);
            eq = 0;
        }
    }
    eq = eq && _sameHits(&got, h, n);
    naive_free(&got);
    return eq;
}

int
queue_eq_unsorted(kd_pqueue *q, struct naive *h)
{
    struct naive got = { 0, 0, NULL };
    int eq = _drain(q, &got);

    if (eq && got.n != h->n) {
        fprintf(stderr, "Queue has %zu hits instead of %zu\n", got.n, h->n);
        eq = 0;
    }
    eq = eq && _sameHits(&got, h, got.n);
    naive_free(&got);
    return eq;
}
