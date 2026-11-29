/*!\file kdtree_cartesian.c
 * \brief The Cartesian metric
 */

#include "kdtree_internal.h"

static float
_cart_dist_sq(const float *a, const float *b, int dim)
{
    float dsq = 0;
    int i;

    for(i = 0; i < dim; i++)
        dsq += kd_sqr(a[i] - b[i]);
    return dsq;
}

/* The nearer of the two faces of the box that cross axis bounds the
   distance from p */
static float
_cart_box_dist_sq(const struct kdNode *node, const float *p, int axis,
                  int dim)
{
    float lo = fabs(p[axis] - node->min[axis]);
    float hi = fabs(p[axis] - node->max[axis]);

    (void) dim;
    return kd_sqr(lo < hi ? lo : hi);
}

static int
_cart_point_in_box(const float *x, const float *min, const float *max,
                   int dim)
{
    int i;

    for(i = 0; i < dim; i++) {
        if (x[i] < min[i] || x[i] > max[i])
            return 0;
    }
    return 1;
}

static int
_cart_box_in_box(const struct kdNode *node, const float *min,
                 const float *max, int dim)
{
    int i;

    for(i = 0; i < dim; i++) {
        if (node->min[i] < min[i] || node->max[i] > max[i])
            return 0;
    }
    return 1;
}

static int
_cart_box_overlaps(const struct kdNode *node, const float *min,
                   const float *max, int dim)
{
    int i;

    for(i = 0; i < dim; i++) {
        if (node->min[i] > max[i] || node->max[i] < min[i])
            return 0;
    }
    return 1;
}

const struct kd_metric_ops *
kd_cartesian_metric(void)
{
    static const struct kd_metric_ops ops = {
        _cart_dist_sq, _cart_box_dist_sq, _cart_point_in_box,
        _cart_box_in_box, _cart_box_overlaps
    };

    return &ops;
}
