/*!\file kdtree_search.c
 * \brief Searches, shared by all metrics
 */

#include "kdtree_internal.h"

/* State of a search around the point p. Only points closer than the
   squared radius r count. */
struct kd_search {
    const kd_tree *tree;
    const float *p;
    float r;
    size_t q;                   /* q-nearest: the number of hits wanted */
    kd_pqueue *res;             /* the hits so far */
    const struct kdNode *best;  /* nearest: the nearest leaf so far */
};

/* Sets *status if status is non-NULL, and returns q */
static kd_pqueue *
_done(kd_status *status, kd_status code, kd_pqueue *q)
{
    if (status)
        *status = code;
    return q;
}

/* Inserts a hit for the leaf node into q. Returns 0 if memory runs
   out. */
static int
_addHit(kd_pqueue *q, const struct kdNode *node, float dist_sq)
{
    struct kd_hit *hit;

    if ((hit = malloc(sizeof *hit)) == NULL)
        return 0;
    hit->location = node->location;
    hit->data = node->data;
    hit->dist_sq = dist_sq;
    if (!kd_pqinsert(q, hit)) {
        free(hit);
        return 0;
    }
    return 1;
}

/* Inserts a hit for every leaf below node into q */
static int
_addSubtree(kd_pqueue *q, const struct kdNode *node)
{
    if (kd_isleaf(node))
        return _addHit(q, node, -1);
    return _addSubtree(q, node->left) && _addSubtree(q, node->right);
}

/* The child of node on the side of p, and the other one */
static void
_children(const struct kdNode *node, const float *p,
          const struct kdNode **nearer, const struct kdNode **further)
{
    if (p[node->split] < node->location[node->split]) {
        *nearer = node->left;
        *further = node->right;
    } else {
        *nearer = node->right;
        *further = node->left;
    }
}

/* Whether part of the box of further, the other child of node, may
   lie within the search radius */
static int
_inReach(const struct kd_search *s, const struct kdNode *node,
         const struct kdNode *further)
{
    return s->tree->ops->box_dist_sq(further, s->p, node->split,
                                     s->tree->dim) < s->r;
}

static void
_nearest(struct kd_search *s, const struct kdNode *node)
{
    const struct kdNode *nearer, *further;
    float dist_sq;

    if (kd_isleaf(node)) {
        dist_sq = s->tree->ops->dist_sq(node->location, s->p, s->tree->dim);
        if (dist_sq < s->r) {
            s->r = dist_sq;
            s->best = node;
        }
        return;
    }
    _children(node, s->p, &nearer, &further);
    _nearest(s, nearer);
    if (_inReach(s, node, further))
        _nearest(s, further);
}

/*!
 * \brief find the nearest neighbor of a point
 *
 * \param tree the tree to search.
 *
 * \param p the point whose nearest neighbor is sought.
 *
 * \param max_dist_sq the squared search radius. Only points closer
 * than that count.
 *
 * \param hit filled with the nearest point if one is found.
 *
 * \return 1 if a point lies within the radius, or 0 if none does or
 * tree, p or hit is NULL
 */
int
kd_nearest(const kd_tree *tree, const float *p, float max_dist_sq,
           struct kd_hit *hit)
{
    struct kd_search s;

    if (!tree || !p || !hit)
        return 0;
    s.tree = tree;
    s.p = p;
    s.r = max_dist_sq;
    s.best = NULL;
    _nearest(&s, tree->root);
    if (!s.best)
        return 0;
    hit->location = s.best->location;
    hit->data = s.best->data;
    hit->dist_sq = s.r;
    return 1;
}

static int
_qnearest(struct kd_search *s, const struct kdNode *node)
{
    const struct kdNode *nearer, *further;
    struct kd_hit *hit;
    float dist_sq;

    if (kd_isleaf(node)) {
        dist_sq = s->tree->ops->dist_sq(node->location, s->p, s->tree->dim);
        if (!(dist_sq < s->r))
            return 1;
        if (!_addHit(s->res, node, dist_sq))
            return 0;

        /* With q hits, only points closer than the farthest one count */
        if (kd_pqsize(s->res) > s->q) {
            kd_pqremove_max(s->res, &hit);
            free(hit);
        }
        if (kd_pqsize(s->res) == s->q) {
            kd_pqpeek_max(s->res, &hit);
            s->r = hit->dist_sq;
        }
        return 1;
    }
    _children(node, s->p, &nearer, &further);
    if (!_qnearest(s, nearer))
        return 0;
    return !_inReach(s, node, further) || _qnearest(s, further);
}

/*!
 * \brief find the q nearest neighbors of a point
 *
 * \param tree the tree to search.
 *
 * \param p the point whose nearest neighbors are sought.
 *
 * \param max_dist_sq the squared search radius. Only points closer
 * than that count.
 *
 * \param q the maximum number of points to return.
 *
 * \param status optional. Set to KD_OK on success, or to the reason
 * for failure.
 *
 * \return a queue of up to q hits, empty if no point lies within the
 * radius, or NULL on failure
 */
kd_pqueue *
kd_qnearest(const kd_tree *tree, const float *p, float max_dist_sq,
            size_t q, kd_status *status)
{
    struct kd_search s;

    if (!tree || !p)
        return _done(status, KD_EINVAL, NULL);

    /* The queue holds q + 1 hits before it drops the farthest */
    if ((s.res = kd_pqinit(q < 1022 ? q + 2 : 1024, KD_ORDERED)) == NULL)
        return _done(status, KD_ENOMEM, NULL);
    if (q == 0)
        return _done(status, KD_OK, s.res);
    s.tree = tree;
    s.p = p;
    s.r = max_dist_sq;
    s.q = q;
    if (!_qnearest(&s, tree->root)) {
        kd_pqfree(s.res);
        return _done(status, KD_ENOMEM, NULL);
    }
    return _done(status, KD_OK, s.res);
}

static int
_range(struct kd_search *s, const struct kdNode *node)
{
    const struct kdNode *nearer, *further;
    float dist_sq;

    if (kd_isleaf(node)) {
        dist_sq = s->tree->ops->dist_sq(node->location, s->p, s->tree->dim);
        return !(dist_sq < s->r) || _addHit(s->res, node, dist_sq);
    }
    _children(node, s->p, &nearer, &further);
    if (!_range(s, nearer))
        return 0;
    return !_inReach(s, node, further) || _range(s, further);
}

/*!
 * \brief find all points within a radius of a point
 *
 * \param tree the tree to search.
 *
 * \param p the center of the search.
 *
 * \param max_dist_sq the squared search radius. Only points closer
 * than that count.
 *
 * \param ordered KD_ORDERED to hand out the hits by distance, or
 * KD_UNORDERED to hand them out in no particular order, which is
 * faster.
 *
 * \param status optional. Set to KD_OK on success, or to the reason
 * for failure.
 *
 * \return a queue of the hits, empty if no point lies within the
 * radius, or NULL on failure
 */
kd_pqueue *
kd_range(const kd_tree *tree, const float *p, float max_dist_sq,
         int ordered, kd_status *status)
{
    struct kd_search s;

    if (!tree || !p)
        return _done(status, KD_EINVAL, NULL);
    if ((s.res = kd_pqinit(16, ordered)) == NULL)
        return _done(status, KD_ENOMEM, NULL);
    s.tree = tree;
    s.p = p;
    s.r = max_dist_sq;
    if (!_range(&s, tree->root)) {
        kd_pqfree(s.res);
        return _done(status, KD_ENOMEM, NULL);
    }
    return _done(status, KD_OK, s.res);
}

static int
_box(const kd_tree *tree, const struct kdNode *node, const float *min,
     const float *max, kd_pqueue *res)
{
    const struct kd_metric_ops *ops = tree->ops;
    const struct kdNode *child;
    int i;

    if (kd_isleaf(node))
        return !ops->point_in_box(node->location, min, max, tree->dim) ||
            _addHit(res, node, -1);
    for(i = 0; i < 2; i++) {
        child = i ? node->right : node->left;
        if (ops->box_in_box(child, min, max, tree->dim)) {
            if (!_addSubtree(res, child))
                return 0;
        } else if (ops->box_overlaps(child, min, max, tree->dim)) {
            if (!_box(tree, child, min, max, res))
                return 0;
        }
    }
    return 1;
}

/*!
 * \brief find all points in a box
 *
 * \param tree the tree to search.
 *
 * \param min the min corner of the box.
 *
 * \param max the max corner of the box.
 *
 * \param status optional. Set to KD_OK on success, or to the reason
 * for failure.
 *
 * \return a queue of the hits in no particular order, each with a
 * dist_sq of -1, or NULL on failure
 *
 * For a spherical tree, a box that crosses RA = 0 is given with
 * min[0] < 0. RA values above pi then count as negative.
 */
kd_pqueue *
kd_box(const kd_tree *tree, const float *min, const float *max,
       kd_status *status)
{
    kd_pqueue *res;

    if (!tree || !min || !max)
        return _done(status, KD_EINVAL, NULL);
    if ((res = kd_pqinit(16, KD_UNORDERED)) == NULL)
        return _done(status, KD_ENOMEM, NULL);
    if (!_box(tree, tree->root, min, max, res)) {
        kd_pqfree(res);
        return _done(status, KD_ENOMEM, NULL);
    }
    return _done(status, KD_OK, res);
}
