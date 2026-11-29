/*! \mainpage libkdtree - A C99 implementation of the kd-tree algorithm
 *
 * \author Jörg Dietrich <astro@joergdietrich.com>
 *
 * Source code and issue tracker:
 * https://github.com/joergdietrich/libkdtree
 *
 * \section intro Introduction
 *
 * libkdtree provides a C99 implementation of kd-trees. Kd-trees are
 * space-partitioning trees that facilitate fast nearest-neighbor and
 * range searches. The present implementation contains two flavors of
 * kd-trees. The first kind of tree is constructed in n-dimensional
 * Euclidean space; the second kind of tree is constructed from data
 * on the 2-d surface of a sphere.
 *
 * Other features are:
 *   - Fast parallelized tree construction using POSIX threads
 *   - Nearest neighbor search
 *   - q-nearest neighbor search
 *   - Range search inside a (hyper-)sphere
 *   - Range search inside a (hyper-)rectangle
 *   - Sorted result lists are stored in an efficient min-max heap
 *   - Storage of arbitrary data associated with each point
 *
 * libkdtree is free software under the GNU Lesser General Public
 * License, version 2.
 *
 * \section install Building and installing
 *
 * Building needs autoconf, automake, libtool and a C99 compiler.
 *
 * \code{.sh}
 * git clone https://github.com/joergdietrich/libkdtree.git
 * cd libkdtree
 * autoreconf -fi
 * ./configure
 * make
 * make check
 * make install
 * \endcode
 *
 * By default only the static library is built; pass
 * <tt>--enable-shared</tt> to configure for a shared one. Programs
 * include kdtree.h and link with <tt>-lkdtree</tt>, plus
 * <tt>-lpthread -lm</tt> against the static library.
 *
 * \section usage Using the library
 *
 * \subsection building Building a tree
 *
 * kd_build() builds a tree from an array of ::kd_point structures,
 * which it reorders in place. The tree copies the coordinates, so the
 * array can be freed afterwards.
 *
 * - \c dim is the number of coordinates per point, and \c metric is
 *   ::KD_CARTESIAN or ::KD_SPHERICAL. A spherical tree has \c dim 2.
 * - \c min and \c max are the corners of a box that holds all points.
 * - \c constr copies a point's data into the tree. Without it, the
 *   tree carries no data. \c destr frees that copy when kd_free()
 *   frees the tree.
 * - \c max_threads sets how many threads build the tree. Use a power
 *   of two; 1 builds in the calling thread.
 *
 * The tree needs at least one point. Searches only read the tree, so
 * several threads can search the same tree at once.
 *
 * \subsection errors Errors
 *
 * kd_build() and the searches that return a queue take an optional
 * ::kd_status pointer. On failure they return NULL and set the status,
 * which kd_strerror() describes. The library prints nothing.
 *
 * \subsection radius Search radius
 *
 * Searches take \c max_dist_sq, the \e squared search radius, by
 * value. Only points closer than that count. kd_dist_sq() measures
 * squared distances the same way as the tree's searches.
 *
 * \subsection spherical Spherical trees
 *
 * Coordinates are in radians. Element 0 is the longitude (right
 * ascension) in [0, 2&pi;], and element 1 is the latitude
 * (declination) in [-&pi;/2, &pi;/2]. Distances are great-circle
 * angles in radians.
 *
 * A box for kd_box() that crosses longitude 0 starts at a negative
 * longitude: -10&deg; to 10&deg; becomes <tt>min[0] = -10&deg;</tt>,
 * <tt>max[0] = 10&deg;</tt> (in radians). Longitudes above &pi; then
 * count as negative, so <tt>max[0]</tt> must not exceed &pi;.
 *
 * \subsection results Results
 *
 * kd_nearest() fills a ::kd_hit and returns 1 if a point lies within
 * the radius. kd_qnearest(), kd_range() and kd_box() return a
 * ::kd_pqueue of hits.
 *
 * - kd_pqsize() gives the number of hits in a queue.
 * - kd_pqremove_min() and kd_pqremove_max() hand out the hits by
 *   increasing or decreasing distance. Hits of \c KD_UNORDERED range
 *   searches and of kd_box() come out in no particular order, and
 *   kd_box() hits have <tt>dist_sq = -1</tt>.
 * - A hit taken out of a queue is the caller's to free with free().
 *   kd_pqfree() frees a queue and the hits still in it.
 *
 * A hit points into the tree, so it is only valid until the tree is
 * freed.
 *
 * \section examples Examples
 *
 * Both examples are built with the library, from
 * <tt>src/nn_cartesian.c</tt> and <tt>src/nn_spherical.c</tt>.
 *
 * \subsection ex_cartesian Cartesian tree
 *
 * Nearest and 5 nearest neighbors of a point in 3-d space.
 *
 * \include nn_cartesian.c
 *
 * \subsection ex_spherical Spherical tree
 *
 * Nearest neighbor and all neighbors within 10&deg; of a point on the
 * sphere.
 *
 * \include nn_spherical.c
 *
 * The longer program <tt>src/example.c</tt> runs every kind of search
 * on either kind of tree and times them.
 */
