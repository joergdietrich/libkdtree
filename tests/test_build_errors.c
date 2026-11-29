#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include <kdtree.h>

#define NPOINTS 1000

/* Builds a Cartesian tree, or a spherical one if spherical is set,
   and checks that the build fails with status want */
static void
expect_failure(struct kd_point *points, const float *min, const float *max,
               int spherical, kd_status want, const char *what)
{
    kd_status status = KD_OK;

    if (kd_build(points, NPOINTS, 2, spherical ? KD_SPHERICAL : KD_CARTESIAN,
                 min, max, NULL, NULL, 1, &status) != NULL ||
        status != want) {
        fprintf(stderr, "%s: status \"%s\" instead of \"%s\"\n", what,
                kd_strerror(status), kd_strerror(want));
        exit(EXIT_FAILURE);
    }
}

/* The build calls copy() from several threads */
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static int ncopies, nfreed, fail_at;

/* Copies an int, failing on call number fail_at. The calls after the
   failure take 1 ms each, so that the build stops them long before
   the other threads could finish. */
static void *
copy(void *data)
{
    struct timespec ms = { 0, 1000000 };
    int *p, n;

    pthread_mutex_lock(&lock);
    n = ++ncopies;
    pthread_mutex_unlock(&lock);
    if (n == fail_at)
        return NULL;
    if (fail_at && n > fail_at)
        nanosleep(&ms, NULL);
    if ((p = malloc(sizeof(int))) == NULL)
        return NULL;
    *p = *(int *) data;
    return p;
}

static void
destroy(void *data)
{
    nfreed++;
    free(data);
}

int
main()
{
    static struct kd_point points[NPOINTS];
    static float coords[NPOINTS][2];
    static int ids[NPOINTS];
    float min[2] = { 0, 0 }, max[2] = { 1, 1 };
    kd_status status;
    kd_tree *tree;
    int i, nthreads;

    srand48(3);
    for(i = 0; i < NPOINTS; i++) {
        coords[i][0] = drand48();
        coords[i][1] = drand48();
        ids[i] = i;
        points[i].point = coords[i];
        points[i].data = &ids[i];
    }

    /* A NaN coordinate makes the build fail */
    coords[NPOINTS / 2][1] = NAN;
    expect_failure(points, min, max, 0, KD_ENAN, "NaN coordinate");
    expect_failure(points, min, max, 1, KD_ENAN, "Spherical NaN coordinate");
    coords[NPOINTS / 2][1] = 0.5;

    /* So does a NaN corner of the bounding box */
    max[1] = NAN;
    expect_failure(points, min, max, 0, KD_ENAN, "NaN box corner");
    max[1] = 1;

    /* And a missing bounding box */
    expect_failure(points, NULL, max, 0, KD_EINVAL, "No min corner");
    expect_failure(points, min, NULL, 1, KD_EINVAL, "No max corner");

    /* A spherical tree needs exactly 2 coordinates */
    if (kd_build(points, NPOINTS, 3, KD_SPHERICAL, min, max, NULL, NULL, 1,
                 &status) != NULL || status != KD_EDIM) {
        fprintf(stderr, "Spherical tree built with 3 coordinates\n");
        exit(EXIT_FAILURE);
    }

    for(nthreads = 1; nthreads <= 4; nthreads *= 4) {
        /* A failing constr makes the build fail, and the copies made
           before it are freed */
        ncopies = nfreed = 0;
        fail_at = NPOINTS / 2;
        if (kd_build(points, NPOINTS, 2, KD_CARTESIAN, min, max, copy,
                     destroy, nthreads, &status) != NULL ||
            status != KD_ECONSTR) {
            fprintf(stderr, "Tree built although constr failed\n");
            exit(EXIT_FAILURE);
        }
        if (nfreed != ncopies - 1) {
            fprintf(stderr, "%d of %d data copies freed after a failed "
                    "build\n", nfreed, ncopies - 1);
            exit(EXIT_FAILURE);
        }
        if (nthreads == 1 && ncopies != fail_at) {
            fprintf(stderr, "constr called %d times after it failed\n",
                    ncopies - fail_at);
            exit(EXIT_FAILURE);
        }

        /* A failure stops the other threads too. With 4 threads each
           builds 250 points. Once the flag is set, each other thread
           makes at most 127 more copies (2 * KD_STOP_EVERY - 1 in
           kdtree_build.c), 381 in all, and 750 if it went on. This
           assumes the failing thread sets the flag before the others
           make 120 copies, which take at least 120 ms in copy(). */
        ncopies = nfreed = 0;
        fail_at = 1;
        if (kd_build(points, NPOINTS, 2, KD_CARTESIAN, min, max, copy,
                     destroy, nthreads, &status) != NULL ||
            status != KD_ECONSTR) {
            fprintf(stderr, "Tree built although the first constr "
                    "failed\n");
            exit(EXIT_FAILURE);
        }
        if (nfreed != ncopies - 1) {
            fprintf(stderr, "%d of %d data copies freed after the first "
                    "constr failed\n", nfreed, ncopies - 1);
            exit(EXIT_FAILURE);
        }
        if (ncopies > NPOINTS / 2) {
            fprintf(stderr, "constr called %d times after the first call "
                    "failed\n", ncopies - 1);
            exit(EXIT_FAILURE);
        }

        /* With a working constr every point gets its data */
        ncopies = nfreed = 0;
        fail_at = 0;
        if ((tree = kd_build(points, NPOINTS, 2, KD_CARTESIAN, min, max,
                             copy, destroy, nthreads, &status)) == NULL ||
            status != KD_OK) {
            fprintf(stderr, "Building the tree failed\n");
            exit(EXIT_FAILURE);
        }
        kd_free(tree);
        if (nfreed != NPOINTS) {
            fprintf(stderr, "%d of %d data copies freed\n", nfreed, NPOINTS);
            exit(EXIT_FAILURE);
        }
    }
    return 0;
}
