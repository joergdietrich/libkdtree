/* Types and functions shared between the library's source files and
   used by its tests. Not installed; programs use kdtree.h. */

#ifndef KDTREE_INTERNAL_H
#define KDTREE_INTERNAL_H

#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "kdtree.h"

/* kdtree_all.c defines KD_INTERNAL as static, so these functions stay
   out of the installed library's symbol table. */
#ifndef KD_INTERNAL
#define KD_INTERNAL
#endif

/* A tree node. Leaves hold the points. An inner node holds the median
   of its subtree along its split axis, and always has two children. */
struct kdNode {
    float *location;            /* dim coordinates */
    float *min;                 /* min corner of the node's box */
    float *max;                 /* max corner of the node's box */
    int split;                  /* axis the node splits at location */
    void *data;                 /* constructed data of a leaf */
    struct kdNode *left;
    struct kdNode *right;
};

/* The operations in which the searches depend on the geometry */
struct kd_metric_ops {
    /* Squared distance between points a and b */
    float (*dist_sq) (const float *a, const float *b, int dim);

    /* Lower bound on the squared distance from p to any point in the
       box of node, a child of a node that splits at axis */
    float (*box_dist_sq) (const struct kdNode *node, const float *p,
                          int axis, int dim);

    /* Whether the point x, the box of node, or part of that box lies
       in the box from min to max */
    int (*point_in_box) (const float *x, const float *min,
                         const float *max, int dim);
    int (*box_in_box) (const struct kdNode *node, const float *min,
                       const float *max, int dim);
    int (*box_overlaps) (const struct kdNode *node, const float *min,
                         const float *max, int dim);
};

struct kd_tree {
    struct kdNode *root;        /* 2 * n - 1 nodes, in pre-order */
    size_t n;
    int dim;
    kd_metric metric;
    const struct kd_metric_ops *ops;
    void (*destr) (void *);
};

/* Slot 0 of d is unused, so size - 1 hits are in the queue. An
   unordered queue keeps its hits in insertion order. */
struct kd_pqueue {
    size_t size;
    size_t avail;
    int ordered;
    struct kd_hit **d;
};

/* Metrics */
KD_INTERNAL const struct kd_metric_ops *kd_cartesian_metric(void);
KD_INTERNAL const struct kd_metric_ops *kd_spherical_metric(void);

/* Utilities */
KD_INTERNAL int kd_isleaf(const struct kdNode *n);
KD_INTERNAL float kd_sqr(float a);

/* Spherical geometry, with points as (RA, Dec) in radians */
KD_INTERNAL float kd_sph_dist(const float *x, const float *y);
KD_INTERNAL int kd_sph_isPointInRect(const float *x, const float *min,
                                     const float *max);
KD_INTERNAL int kd_sph_isRectInRect(const struct kdNode *node,
                                    const float *min, const float *max);

/* Result queues */
KD_INTERNAL kd_pqueue *kd_pqinit(size_t n, int ordered);
KD_INTERNAL int kd_pqinsert(kd_pqueue *q, struct kd_hit *hit);

#endif                          /* KDTREE_INTERNAL_H */
