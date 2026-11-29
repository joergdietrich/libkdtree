/*!\file kdtree_build.c
 * \brief Building and freeing trees, and the tree accessors
 */

#include "kdtree_internal.h"

/* Every path to a leaf in a tree of at least KD_STOP_EVERY points
   passes through one or two subtrees of KD_STOP_EVERY to
   2 * KD_STOP_EVERY - 1 points. Threads check the stop flag at the
   first of them only, so once per path. After a constr fails, each
   other thread calls constr at most 2 * KD_STOP_EVERY - 1 more times. */
#define KD_STOP_EVERY 64

/* Set by the first failing constr, so that the other threads stop */
struct kd_stop {
    pthread_mutex_t lock;
    int failed;
};

/* Arguments for building a subtree, possibly in its own thread */
struct kd_thread_data {
    int max_threads;
    struct kd_point *points;    /* points of the subtree */
    size_t nPoints;             /* number of points */
    void *(*constr) (void *);
    struct kd_stop *stop;
    int checked;                /* whether an ancestor checked stop */
    struct kdNode *nodes;       /* the subtree's 2 * nPoints - 1 nodes */
    float *coords;              /* their coordinates, 3 * dim per node */
    int depth;
    int dim;
};

static void *kd_doBuildTree(void *threadarg);

/* Whether constr has failed in any thread */
static int
_stopped(struct kd_stop *stop)
{
    int failed;

    pthread_mutex_lock(&stop->lock);
    failed = stop->failed;
    pthread_mutex_unlock(&stop->lock);
    return failed;
}

/* Copies a leaf's data with constr. Returns 0 and stops the build if
   constr fails. */
static int
_construct(struct kd_thread_data *a, struct kdNode *node)
{
    void *data = a->points[0].data;

    node->data = a->constr(data);
    if (node->data || !data)
        return 1;
    pthread_mutex_lock(&a->stop->lock);
    a->stop->failed = 1;
    pthread_mutex_unlock(&a->stop->lock);
    return 0;
}

inline float
kd_sqr(float x)
{
    return x == 0.0 ? 0.0 : x * x;
}

inline int
kd_isleaf(const struct kdNode *n)
{
    return (n->left || n->right) ? 0 : 1;
}

/*!
 * \brief describe a status
 *
 * \param status a status set by kd_build() or a search
 *
 * \return a short description, which the caller must not free
 */
const char *
kd_strerror(kd_status status)
{
    switch (status) {
    case KD_OK:
        return "no error";
    case KD_ENOMEM:
        return "out of memory";
    case KD_EINVAL:
        return "missing or invalid argument";
    case KD_ENOPOINTS:
        return "no points";
    case KD_EDIM:
        return "invalid dimension";
    case KD_ENAN:
        return "NaN coordinate";
    case KD_ETOOMANY:
        return "too many points";
    case KD_ECONSTR:
        return "constructor failed";
    }
    return "unknown error";
}

/* ******************************************************************
   
   Functions for building and destroying trees 

   ******************************************************************** */
static void
_swapPoints(struct kd_point *points, size_t i, size_t j)
{
    struct kd_point tmp = points[i];

    points[i] = points[j];
    points[j] = tmp;
}

/* Median of the coordinates of three points along axis */
static float
_median3(struct kd_point *points, size_t i, size_t j,
         size_t k, int axis)
{
    float a = points[i].point[axis];
    float b = points[j].point[axis];
    float c = points[k].point[axis];

    if (a < b)
        return b < c ? b : (a < c ? c : a);
    return a < c ? a : (b < c ? c : b);
}

/* Restores the max-heap order along axis below root, in a heap of n
   points */
static void
_siftDown(struct kd_point *points, size_t root, size_t n,
          int axis)
{
    size_t child;

    while ((child = 2 * root + 1) < n) {
        if (child + 1 < n &&
            points[child].point[axis] < points[child + 1].point[axis])
            child++;
        if (!(points[root].point[axis] < points[child].point[axis]))
            return;
        _swapPoints(points, root, child);
        root = child;
    }
}

/* Sorts n points along axis in O(n log n) time for any input order */
static void
_heapSort(struct kd_point *points, size_t n, int axis)
{
    size_t i;

    for(i = n / 2; i-- > 0;)
        _siftDown(points, i, n, axis);
    for(i = n - 1; i > 0; i--) {
        _swapPoints(points, 0, i);
        _siftDown(points, 0, i, axis);
    }
}

/* Reorders the n points so that points[k] holds the point a full sort
   along axis would put there, with no greater coordinate before it and
   no smaller one after it. This is quickselect with a three-way
   partition, which keeps runs of equal coordinates linear. Like
   introselect, it sorts the remaining range once it has used 2 log2(n)
   partitions, so inputs that defeat the median-of-3 pivot cost
   O(n log n) instead of O(n^2). */
static void
_selectPoint(struct kd_point *points, size_t n, size_t k,
             int axis)
{
    size_t lo = 0, hi = n - 1, m;
    int rounds = 0;

    for(m = n; m > 1; m >>= 1)
        rounds += 2;

    while (lo < hi) {
        size_t lt = lo, i = lo, gt = hi;
        float pivot;

        if (rounds-- == 0) {
            _heapSort(points + lo, hi - lo + 1, axis);
            return;
        }
        pivot = _median3(points, lo, lo + (hi - lo) / 2, hi, axis);

        /*
         * Partition [lo, hi] into coordinates below the pivot at
         * [lo, lt), equal to it at [lt, gt] and above it at (gt, hi].
         * The pivot occurs in the range, so gt never drops below lo.
         */
        while (i <= gt) {
            float x = points[i].point[axis];

            if (x < pivot)
                _swapPoints(points, lt++, i++);
            else if (x > pivot)
                _swapPoints(points, i, gt--);
            else
                i++;
        }
        if (k < lt)
            hi = lt - 1;
        else if (k > gt)
            lo = gt + 1;
        else
            return;
    }
}

/* Returns 1 if any of the n points has a NaN coordinate */
static int
_hasNaN(struct kd_point *points, size_t n, int dim)
{
    size_t i;
    int j;

    for(i = 0; i < n; i++)
        for(j = 0; j < dim; j++)
            if (isnan(points[i].point[j]))
                return 1;
    return 0;
}

/* Returns 1 if a corner of the box from min to max has a NaN coordinate */
static int
_boxHasNaN(const float *min, const float *max, int dim)
{
    int j;

    for(j = 0; j < dim; j++)
        if (isnan(min[j]) || isnan(max[j]))
            return 1;
    return 0;
}

/* Points the node at its slot of 3 * dim floats, which holds its
   location, then its min corner, then its max corner. */
static void
_placeNode(struct kdNode *node, float *coords, int dim)
{
    node->location = coords;
    node->min = coords + dim;
    node->max = coords + 2 * dim;
}

/* Hands the data of every node below and including node to destr */
static void
_destroyData(struct kdNode *node, void (*destr) (void *))
{
    if (node == NULL)
        return;
    _destroyData(node->left, destr);
    _destroyData(node->right, destr);
    if (node->data)
        destr(node->data);
}

/* Sets *status if status is non-NULL, and returns NULL */
static kd_tree *
_fail(kd_status *status, kd_status code)
{
    if (status)
        *status = code;
    return NULL;
}

/*!
 * \brief build a kd-tree
 *
 * \param points an array of n points. The array is reordered.
 *
 * \param n the number of points.
 *
 * \param dim the number of coordinates per point. A spherical tree
 * needs 2, for (RA, Dec) in radians.
 *
 * \param metric KD_CARTESIAN or KD_SPHERICAL.
 *
 * \param min the min corner of a box containing all points.
 *
 * \param max the max corner of that box.
 *
 * \param constr an optional function that copies each point's data
 * into the tree. If it returns NULL for non-NULL data, the build fails,
 * and the other build threads stop soon after.
 *
 * \param destr an optional function that frees the data constr made.
 * kd_free() and a failing build call it.
 *
 * \param max_threads the maximal number of threads to build with. The
 * threads are unbalanced if this is not a power of 2.
 *
 * \param status optional. Set to KD_OK on success, or to the reason
 * for failure.
 *
 * \return the tree, or NULL on failure
 *
 * The tree occupies three blocks of memory: the tree itself, its
 * 2 * n - 1 nodes and their coordinates.
 */
kd_tree *
kd_build(struct kd_point *points, size_t n, int dim, kd_metric metric,
         const float *min, const float *max, void *(*constr) (void *),
         void (*destr) (void *), int max_threads, kd_status *status)
{
    struct kd_thread_data arg;
    struct kd_stop stop;
    int built;
    struct kdNode *nodes;
    kd_tree *tree;
    float *coords;
    size_t nnodes, stride;

    if (!points || n == 0)
        return _fail(status, KD_ENOPOINTS);
    if (!min || !max || (metric != KD_CARTESIAN && metric != KD_SPHERICAL))
        return _fail(status, KD_EINVAL);
    if (dim < 1 || (metric == KD_SPHERICAL && dim != 2))
        return _fail(status, KD_EDIM);
    if (_hasNaN(points, n, dim) || _boxHasNaN(min, max, dim))
        return _fail(status, KD_ENAN);
    stride = 3 * (size_t) dim;
    if (n > SIZE_MAX / (2 * stride * sizeof(float)))
        return _fail(status, KD_ETOOMANY);
    nnodes = 2 * n - 1;

    tree = malloc(sizeof *tree);
    nodes = calloc(nnodes, sizeof *nodes);
    coords = malloc(nnodes * stride * sizeof *coords);
    if (!tree || !nodes || !coords) {
        free(tree);
        free(nodes);
        free(coords);
        return _fail(status, KD_ENOMEM);
    }
    tree->root = nodes;
    tree->n = n;
    tree->dim = dim;
    tree->metric = metric;
    tree->ops = metric == KD_SPHERICAL ? kd_spherical_metric()
        : kd_cartesian_metric();
    tree->destr = destr;

    _placeNode(nodes, coords, dim);
    memcpy(nodes->min, min, dim * sizeof(float));
    memcpy(nodes->max, max, dim * sizeof(float));

    arg.points = points;
    arg.nPoints = n;
    arg.constr = constr;
    arg.stop = &stop;
    arg.checked = 0;
    arg.nodes = nodes;
    arg.coords = coords;
    arg.depth = 0;
    arg.max_threads = max_threads;
    arg.dim = dim;
    stop.failed = 0;
    if (constr && pthread_mutex_init(&stop.lock, NULL)) {
        kd_free(tree);
        return _fail(status, KD_ENOMEM);
    }
    built = kd_doBuildTree(&arg) != NULL;
    if (constr)
        pthread_mutex_destroy(&stop.lock);
    if (!built) {
        kd_free(tree);
        return _fail(status, KD_ECONSTR);
    }
    if (status)
        *status = KD_OK;
    return tree;
}

/* Builds a subtree into the nodes and coordinates of a->nodes and
   a->coords, laid out in pre-order. The caller has placed the root of
   the subtree and filled in its box. */
static void *
kd_doBuildTree(void *threadarg)
{
    struct kd_thread_data *a = threadarg;
    struct kd_thread_data arg[2];
    struct kdNode *node = a->nodes, *child[2];
    size_t box = a->dim * sizeof(float);
    size_t stride = 3 * (size_t) a->dim;
    pthread_t threads[2];
    int threaded[2];
    size_t pivot;
    int axis, i;
    void *ret;

    if (a->constr && !a->checked && a->nPoints >= KD_STOP_EVERY &&
        a->nPoints < 2 * KD_STOP_EVERY) {
        if (_stopped(a->stop))
            return NULL;
        a->checked = 1;         /* copied into both children below */
    }

    axis = a->depth % a->dim;
    node->split = axis;
    if (a->nPoints == 1) {
        memcpy(node->location, a->points[0].point, box);
        return !a->constr || _construct(a, node) ? node : NULL;
    }

    /*
     * The median along the split axis becomes this node, with the
     * points below it to its left and those above it to its right
     */
    pivot = a->nPoints / 2;
    _selectPoint(a->points, a->nPoints, pivot, axis);
    memcpy(node->location, a->points[pivot].point, box);

    /*
     * The left subtree of 2 * pivot - 1 nodes follows this node, and
     * the right subtree follows the left one. Each child gets this
     * node's box with one side moved to the split.
     */
    node->left = node + 1;
    node->right = node + 2 * pivot;
    for(i = 0; i < 2; i++) {
        child[i] = i ? node->right : node->left;
        arg[i] = *a;
        arg[i].nodes = child[i];
        arg[i].coords = a->coords + (child[i] - node) * stride;
        arg[i].depth = a->depth + 1;
        arg[i].max_threads = a->max_threads / 2;
        _placeNode(child[i], arg[i].coords, a->dim);
        memcpy(child[i]->min, node->min, box);
        memcpy(child[i]->max, node->max, box);
    }
    node->left->max[axis] = node->location[axis];
    node->right->min[axis] = node->location[axis];
    arg[0].nPoints = pivot;
    arg[1].points = a->points + pivot;
    arg[1].nPoints = a->nPoints - pivot;

    /*
     * Build each child in a new thread if allowed. A child whose
     * thread cannot be started is built in this thread, unless the
     * left child has already failed.
     */
    for(i = 0; i < 2; i++)
        threaded[i] = a->max_threads > 1 &&
            !pthread_create(&threads[i], NULL, kd_doBuildTree, &arg[i]);
    for(i = 0; i < 2; i++) {
        if (threaded[i]) {
            pthread_join(threads[i], &ret);
            child[i] = ret;
        } else if (i == 0 || child[0]) {
            child[i] = kd_doBuildTree(&arg[i]);
        } else {
            child[i] = NULL;
        }
    }
    return child[0] && child[1] ? node : NULL;
}


/*!
 * \brief free a tree
 *
 * \param tree a tree returned by kd_build(), or NULL. The destructor
 * given to kd_build() is called for the data of every point that has
 * any.
 */
void
kd_free(kd_tree *tree)
{
    if (tree == NULL)
        return;
    if (tree->destr)
        _destroyData(tree->root, tree->destr);

    /* The root starts both the node and the coordinate block */
    free(tree->root->location);
    free(tree->root);
    free(tree);
}

/*!
 * \brief the number of points in a tree, or 0 for NULL
 */
size_t
kd_tree_size(const kd_tree *tree)
{
    return tree ? tree->n : 0;
}

/*!
 * \brief the number of coordinates per point of a tree, or 0 for NULL
 */
int
kd_tree_dim(const kd_tree *tree)
{
    return tree ? tree->dim : 0;
}

/*!
 * \brief the metric of a tree, or KD_CARTESIAN for NULL
 */
kd_metric
kd_tree_metric(const kd_tree *tree)
{
    return tree ? tree->metric : KD_CARTESIAN;
}

/*!
 * \brief squared distance between two points in a tree's metric
 *
 * \param tree the tree whose dimension and metric to use
 *
 * \param a the first point
 *
 * \param b the second point
 *
 * \return the squared Euclidean distance for a Cartesian tree, or the
 * squared great-circle distance in radians² for a spherical tree, or
 * -1 if any argument is NULL
 */
float
kd_dist_sq(const kd_tree *tree, const float *a, const float *b)
{
    if (!tree || !a || !b)
        return -1;
    return tree->ops->dist_sq(a, b, tree->dim);
}
