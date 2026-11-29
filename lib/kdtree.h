/*! \file kdtree.h
 * \brief Include file for the kdtree library
 */

#ifndef KDTREE_H
#define KDTREE_H

#include <stddef.h>

/*!
 * \brief why a call failed
 */
typedef enum kd_status {
    KD_OK = 0,          /*!<no error */
    KD_ENOMEM,          /*!<memory or another system resource ran out */
    KD_EINVAL,          /*!<a required argument is NULL, or the metric is unknown */
    KD_ENOPOINTS,       /*!<no points were given */
    KD_EDIM,            /*!<dim is below 1, or not 2 for a spherical tree */
    KD_ENAN,            /*!<a point or box coordinate is NaN */
    KD_ETOOMANY,        /*!<too many points to address */
    KD_ECONSTR          /*!<the constructor returned NULL for non-NULL data */
} kd_status;

/*!
 * \brief the geometry of a tree
 */
typedef enum kd_metric {
    KD_CARTESIAN,       /*!<squared Euclidean distance in dim dimensions */
    KD_SPHERICAL        /*!<squared great-circle distance between
                         * (RA, Dec) points in radians */
} kd_metric;

/*!
 * \brief input point for building a tree
 *
 * The tree copies the coordinates, and copies the data only through
 * the constructor passed to kd_build(). The array of kd_points can be
 * freed once the tree is built.
 */
struct kd_point {
    const float *point;         /*!<the point's dim coordinates */
    void *data;                 /*!<optional data, handed to the constructor */
};

/*!
 * \brief a kd-tree
 *
 * Opaque. Holds the points, the dimension, the metric and the
 * destructor for the data.
 */
typedef struct kd_tree kd_tree;

/*!
 * \brief a search result
 *
 * Searches allocate each hit. The caller frees a hit with free() after
 * taking it out of its queue.
 */
struct kd_hit {
    const float *location;      /*!<the point's coordinates in the tree */
    void *data;                 /*!<the point's constructed data, or NULL */
    float dist_sq;              /*!<squared distance from the query point,
                                 * or -1 for kd_box() */
};

/*!
 * \brief a queue of search results
 *
 * Opaque. A min-max heap that hands out hits by increasing or
 * decreasing distance from the query point.
 */
typedef struct kd_pqueue kd_pqueue;

/*! Range searches return their results ordered by distance */
#define KD_ORDERED (1)
/*! Range searches return their results in no particular order */
#define KD_UNORDERED (0)

const char *kd_strerror(kd_status status);

/* Trees */
kd_tree *kd_build(struct kd_point *points, size_t n, int dim,
                  kd_metric metric, const float *min, const float *max,
                  void *(*constr) (void *), void (*destr) (void *),
                  int max_threads, kd_status *status);
void kd_free(kd_tree *tree);
size_t kd_tree_size(const kd_tree *tree);
int kd_tree_dim(const kd_tree *tree);
kd_metric kd_tree_metric(const kd_tree *tree);
float kd_dist_sq(const kd_tree *tree, const float *a, const float *b);

/* Searches */
int kd_nearest(const kd_tree *tree, const float *p, float max_dist_sq,
               struct kd_hit *hit);
kd_pqueue *kd_qnearest(const kd_tree *tree, const float *p,
                       float max_dist_sq, size_t q, kd_status *status);
kd_pqueue *kd_range(const kd_tree *tree, const float *p,
                    float max_dist_sq, int ordered, kd_status *status);
kd_pqueue *kd_box(const kd_tree *tree, const float *min, const float *max,
                  kd_status *status);

/* Result queues */
size_t kd_pqsize(const kd_pqueue *q);
int kd_pqremove_min(kd_pqueue *q, struct kd_hit **hit);
int kd_pqremove_max(kd_pqueue *q, struct kd_hit **hit);
int kd_pqpeek_min(const kd_pqueue *q, struct kd_hit **hit);
int kd_pqpeek_max(const kd_pqueue *q, struct kd_hit **hit);
void kd_pqfree(kd_pqueue *q);

#endif                          /* KDTREE_H */
