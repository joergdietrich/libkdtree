/*!\file kdtree_spherical.c
 * \brief The spherical metric, for (RA, Dec) points in radians
 */

#include "kdtree_internal.h"

/* Great-circle distance in radians. The haversine formula stays
   accurate for small separations. */
inline float
kd_sph_dist(const float *x, const float *y)
{
    double sdec, sra, h;

    sdec = sin((x[1] - y[1]) / 2);
    sra = sin((x[0] - y[0]) / 2);
    h = sdec * sdec + cos(x[1]) * cos(y[1]) * sra * sra;

    /* Rounding can push h past 1 for antipodal points. A NaN h stays
       NaN, which fmin() would turn into 1. */
    return 2 * asin(sqrt(h > 1 ? 1 : h));
}

static float
_sph_dist_sq(const float *a, const float *b, int dim)
{
    (void) dim;
    return kd_sqr(kd_sph_dist(a, b));
}

static float
_sph_bearing(const float *p1, const float *p2)
{
    float x, y;

    x = cos(p1[1]) * sin(p2[1]) - sin(p1[1]) * cos(p2[1]) * cos(p2[0] - p1[0]);
    y = sin(p2[0] - p1[0]) * cos(p2[1]);
    return atan2(y, x);
}

/* Cross-track distance of p3 from the great circle through p1 and p2 */
static float
_sph_xtd(const float *p1, const float *p2, const float *p3)
{
    float d13, theta13, theta12;

    d13 = kd_sph_dist(p1, p3);
    theta13 = _sph_bearing(p1, p3);
    theta12 = _sph_bearing(p1, p2);
    return asin(sin(d13) * sin(theta13 - theta12));
}

/* Distance from p to the parallel at the Dec of corner, along the
   meridian of p */
static float
_sph_dec_dist(const float *corner, const float *p)
{
    float q[2];

    q[0] = p[0];
    q[1] = corner[1];
    return kd_sph_dist(p, q);
}

/* The sides of the box that cross axis bound the distance from p. The
   meridians at RA min and max are great circles, so their distance is
   the cross-track distance. The parallels at Dec min and max are not,
   so their distance runs along the meridian of p. */
static float
_sph_box_dist_sq(const struct kdNode *node, const float *p, int axis,
                 int dim)
{
    float p1[2], p2[2], lo, hi;

    (void) dim;
    if (axis == 0) {
        p1[0] = node->min[0];
        p1[1] = node->max[1];
        p2[0] = node->max[0];
        p2[1] = node->min[1];
        lo = kd_sqr(_sph_xtd(node->min, p1, p));
        hi = kd_sqr(_sph_xtd(p2, node->max, p));
    } else {
        lo = kd_sqr(_sph_dec_dist(node->min, p));
        hi = kd_sqr(_sph_dec_dist(node->max, p));
    }
    return lo < hi ? lo : hi;
}

/* A query box with min[0] < 0 wraps around RA = 0 and sees RA > pi as
   negative. Returns ra in the frame of that box. */
static double
_sph_queryRA(double ra, const float *min)
{
    return (min[0] < 0 && ra > M_PI) ? ra - 2 * M_PI : ra;
}

/* Maps the RA extent of node into the frame of the query box with
   lower corner min. An extent that straddles the wrap at RA = pi
   splits in two. Writes the intervals to lo and hi and returns their
   number. */
static int
_sph_nodeRA(const struct kdNode *node, const float *min, double *lo,
            double *hi)
{
    if (min[0] < 0 && node->min[0] <= M_PI && node->max[0] > M_PI) {
        lo[0] = node->min[0];
        hi[0] = M_PI;
        lo[1] = -M_PI;
        hi[1] = node->max[0] - 2 * M_PI;
        return 2;
    }
    lo[0] = _sph_queryRA(node->min[0], min);
    hi[0] = _sph_queryRA(node->max[0], min);
    return 1;
}

/* Returns 1 if the point x is in the box from min to max */
int
kd_sph_isPointInRect(const float *x, const float *min, const float *max)
{
    double ra;

    if (x[1] < min[1] || x[1] > max[1])
        return 0;

    ra = _sph_queryRA(x[0], min);
    return ra >= min[0] && ra <= max[0];
}

/* Returns 1 if the box of node is inside the box from min to max */
int
kd_sph_isRectInRect(const struct kdNode *node, const float *min,
                    const float *max)
{
    double lo[2], hi[2];
    int i, n;

    if (node->min[1] < min[1] || node->max[1] > max[1])
        return 0;

    n = _sph_nodeRA(node, min, lo, hi);
    for(i = 0; i < n; i++) {
        if (lo[i] < min[0] || hi[i] > max[0])
            return 0;
    }
    return 1;
}

/* Returns 1 if the box of node overlaps the box from min to max */
static int
_sph_rectOverlapsRect(const struct kdNode *node, const float *min,
                      const float *max)
{
    double lo[2], hi[2];
    int i, n;

    if (node->min[1] > max[1] || node->max[1] < min[1])
        return 0;

    n = _sph_nodeRA(node, min, lo, hi);
    for(i = 0; i < n; i++) {
        if (lo[i] <= max[0] && hi[i] >= min[0])
            return 1;
    }
    return 0;
}

static int
_sph_point_in_box(const float *x, const float *min, const float *max,
                  int dim)
{
    (void) dim;
    return kd_sph_isPointInRect(x, min, max);
}

static int
_sph_box_in_box(const struct kdNode *node, const float *min,
                const float *max, int dim)
{
    (void) dim;
    return kd_sph_isRectInRect(node, min, max);
}

static int
_sph_box_overlaps(const struct kdNode *node, const float *min,
                  const float *max, int dim)
{
    (void) dim;
    return _sph_rectOverlapsRect(node, min, max);
}

const struct kd_metric_ops *
kd_spherical_metric(void)
{
    static const struct kd_metric_ops ops = {
        _sph_dist_sq, _sph_box_dist_sq, _sph_point_in_box,
        _sph_box_in_box, _sph_box_overlaps
    };

    return &ops;
}
