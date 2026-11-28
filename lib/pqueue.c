/*!\file pqueue.c
 * \brief Two-ended priority queues (min-max heap)
 *
 * Implementation of a min-max heap (two-ended priority queue) as
 * introduced by Atkinson et al. (1986), Communications of the ACM 10,
 * 996.
 */

#include "kdtree_internal.h"

#define PQPRIO(p) (p->dist_sq)

static int floorLog2(size_t n);
static int is_max_level(size_t i);
static size_t get_max_index(const kd_pqueue *q);
static size_t pq_get_min_child_index(kd_pqueue *q, size_t i);
static size_t pq_get_max_child_index(kd_pqueue *q, size_t i);
static void pq_swap_nodes(kd_pqueue *q, size_t i, size_t j);
static void trickle_down(kd_pqueue *q, size_t i);
static void trickle_down_min(kd_pqueue *q, size_t i);
static void trickle_down_max(kd_pqueue *q, size_t i);
static void bubble_up(kd_pqueue *q, size_t i);
static void bubble_up_min(kd_pqueue *q, size_t i);
static void bubble_up_max(kd_pqueue *q, size_t i);



/**********************************************************************
 *
 *  We start with some general helper functions 
 *
 */

/* Returns the floor of the binary logarithm of n, or -1 if n is 0 */
static inline int
floorLog2(size_t n)
{
    int pos = -1;

    while (n) {
        n >>= 1;
        pos++;
    }
    return pos;
}


/* 
   Returns 1 if i is a max-sorted level, return 0 otherwise
   (min-sorted level). 
*/
static inline int
is_max_level(size_t i)
{
    return floorLog2(i) % 2;
}



/* Swap nodes i and j in the priority queue q */
static void
pq_swap_nodes(kd_pqueue *q, size_t i, size_t j)
{
    struct kd_hit *tmp;

    tmp = q->d[i];
    q->d[i] = q->d[j];
    q->d[j] = tmp;
}


/* Return the array index of the maximum node */
static size_t
get_max_index(const kd_pqueue *q)
{

    size_t i;
    if (!q)
        return 0;

    switch (q->size) {
    case 1:{
            /*
             * Empty queue 
             */
            i = 0;
            break;
        }
    case 2:{
            /*
             * this is the only element (min and max) 
             */
            i = 1;
            break;
        }
    case 3:{
            /*
             * This is the only element on the max level 
             */
            i = 2;
            break;
        }
    default:{
            /*
             * Return the greater of the two elements on the max level 
             */
            if (PQPRIO(q->d[2]) > PQPRIO(q->d[3]))
                i = 2;
            else
                i = 3;
        }
    }
    return i;
}


/* End of general helper functions */

/* 
 *
 *  Functions to support insertion 
 *
 */

/* Move a node up the tree */
static void
bubble_up_min(kd_pqueue *q, size_t i)
{
    /*
     * if node has a grandparent 
     */
    if (i > 3 && PQPRIO(q->d[i]) < PQPRIO(q->d[i / 4])) {
        pq_swap_nodes(q, i, i / 4);
        bubble_up_min(q, i / 4);
    }
}


static void
bubble_up_max(kd_pqueue *q, size_t i)
{
    /*
     * if node has a grandparent 
     */
    if (i > 3 && PQPRIO(q->d[i]) > PQPRIO(q->d[i / 4])) {
        pq_swap_nodes(q, i, i / 4);
        bubble_up_max(q, i / 4);
    }
}


static void
bubble_up(kd_pqueue *q, size_t i)
{
    if (!is_max_level(i)) {
        if (i > 1 && PQPRIO(q->d[i]) > PQPRIO(q->d[i / 2])) {
            pq_swap_nodes(q, i, i / 2);
            bubble_up_max(q, i / 2);
        } else {
            bubble_up_min(q, i);
        }
    } else {
        if (i > 1 && PQPRIO(q->d[i]) < PQPRIO(q->d[i / 2])) {
            pq_swap_nodes(q, i, i / 2);
            bubble_up_min(q, i / 2);
        } else {
            bubble_up_max(q, i);
        }
    }
}


/*
 *
 * Functions to support node removal
 *
 */

/* Get index of the smallest child or grandchild of q->d[i].
   Caller must ensure that q->d[i] has at least one child. */
static size_t
pq_get_min_child_index(kd_pqueue *q, size_t i)
{
    size_t m;

    /*
     * First Child 
     */
    m = 2 * i;
    /*
     * Second Child 
     */
    if (q->size > 2 * i + 1)
        if (PQPRIO(q->d[m]) > PQPRIO(q->d[2 * i + 1]))
            m = 2 * i + 1;
    /*
     * First child of first child 
     */
    if (q->size > 4 * i)
        if (PQPRIO(q->d[m]) > PQPRIO(q->d[4 * i]))
            m = 4 * i;
    /*
     * Second child of first child 
     */
    if (q->size > 4 * i + 1)
        if (PQPRIO(q->d[m]) > PQPRIO(q->d[4 * i + 1]))
            m = 4 * i + 1;
    /*
     * First Child of second child 
     */
    if (q->size > 2 * (2 * i + 1))
        if (PQPRIO(q->d[m]) > PQPRIO(q->d[2 * (2 * i + 1)]))
            m = 2 * (2 * i + 1);
    /*
     * Second child of second child 
     */
    if (q->size > 2 * (2 * i + 1) + 1)
        if (PQPRIO(q->d[m]) > PQPRIO(q->d[2 * (2 * i + 1) + 1]))
            m = 2 * (2 * i + 1) + 1;
    return m;
}

/* Get index of the largest children and grandchildren of q->d[i].
   Caller must ensure that q->d[i] has at least one child. */
static size_t
pq_get_max_child_index(kd_pqueue * q, size_t i)
{
    size_t m;

    /*
     * First Child 
     */
    m = 2 * i;
    /*
     * Second Child 
     */
    if (q->size > 2 * i + 1)
        if (PQPRIO(q->d[m]) < PQPRIO(q->d[2 * i + 1]))
            m = 2 * i + 1;
    /*
     * First child of first child 
     */
    if (q->size > 4 * i)
        if (PQPRIO(q->d[m]) < PQPRIO(q->d[4 * i]))
            m = 4 * i;
    /*
     * Second child of first child 
     */
    if (q->size > 4 * i + 1)
        if (PQPRIO(q->d[m]) < PQPRIO(q->d[4 * i + 1]))
            m = 4 * i + 1;
    /*
     * First Child of second child 
     */
    if (q->size > 2 * (2 * i + 1))
        if (PQPRIO(q->d[m]) < PQPRIO(q->d[2 * (2 * i + 1)]))
            m = 2 * (2 * i + 1);
    /*
     * Second child of second child 
     */
    if (q->size > 2 * (2 * i + 1) + 1)
        if (PQPRIO(q->d[m]) < PQPRIO(q->d[2 * (2 * i + 1) + 1]))
            m = 2 * (2 * i + 1) + 1;
    return m;
}


/* Move a node down the tree */
static void
trickle_down(kd_pqueue *q, size_t i)
{
    if (is_max_level(i))
        trickle_down_max(q, i);
    else
        trickle_down_min(q, i);
}


static void
trickle_down_max(kd_pqueue *q, size_t i)
{
    size_t m;

    /*
     * if A[i] has children 
     */
    if (q->size > 2 * i) {
        /*
         * m := Index of the largest child or grandchild of A[i] 
         */
        m = pq_get_max_child_index(q, i);
        /*
         * if A[m] is a grandchild of A[i] 
         */
        if (m / 4 == i) {
            if (PQPRIO(q->d[m]) > PQPRIO(q->d[i]))
                pq_swap_nodes(q, i, m);
            if (PQPRIO(q->d[m]) < PQPRIO(q->d[m / 2]))
                pq_swap_nodes(q, m, m / 2);
            trickle_down_max(q, m);
        } else {
            /*
             * A[m] is a child of A[i] 
             */
            if (PQPRIO(q->d[m]) > PQPRIO(q->d[i]))
                pq_swap_nodes(q, i, m);
        }
    }
}

static void
trickle_down_min(kd_pqueue *q, size_t i)
{
    size_t m;

    /*
     * if A[i] has children 
     */
    if (q->size > 2 * i) {
        /*
         * m := Index of the smallest child or grandchild of A[i] 
         */
        m = pq_get_min_child_index(q, i);
        /*
         * if A[m] is a grandchild of A[i] 
         */
        if (m / 4 == i) {
            if (PQPRIO(q->d[m]) < PQPRIO(q->d[i]))
                pq_swap_nodes(q, i, m);
            if (PQPRIO(q->d[m]) > PQPRIO(q->d[m / 2]))
                pq_swap_nodes(q, m, m / 2);
            trickle_down_min(q, m);
        } else {
            /*
             * A[m] is a child of A[i] 
             */
            if (PQPRIO(q->d[m]) < PQPRIO(q->d[i]))
                pq_swap_nodes(q, i, m);
        }
    }
}




/* 
 ***********************************************************************
 *
 *                USER FUNCTIONS
 *
 ***********************************************************************
 */

/*
 * Returns an empty queue with n slots allocated up front. Slot 0 is
 * unused, so they hold n - 1 hits; an n below 2 counts as 2. The
 * queue doubles whenever it fills up. An unordered queue skips the
 * heap ordering. Returns NULL if memory runs out.
 */
kd_pqueue *
kd_pqinit(size_t n, int ordered)
{
    kd_pqueue *q;

    if (n < 2)
        n = 2;
    if (n > SIZE_MAX / sizeof *q->d || !(q = malloc(sizeof *q)))
        return NULL;
    if (!(q->d = malloc(n * sizeof *q->d))) {
        free(q);
        return NULL;
    }
    q->avail = n;
    q->size = 1;
    q->ordered = ordered;
    return q;
}


/*
 * Inserts hit into the queue q. Returns 1 on success, or 0 if the
 * queue could not grow.
 */
int
kd_pqinsert(kd_pqueue *q, struct kd_hit *hit)
{
    struct kd_hit **tmp;
    size_t i;

    if (q->size >= q->avail) {
        if (q->avail > SIZE_MAX / 2 / sizeof *tmp ||
            !(tmp = realloc(q->d, 2 * q->avail * sizeof *tmp)))
            return 0;
        q->d = tmp;
        q->avail *= 2;
    }
    i = q->size++;
    q->d[i] = hit;
    if (q->ordered)
        bubble_up(q, i);
    return 1;
}


/*!
 * \brief the number of hits in a queue
 *
 * \param q a queue returned by a search
 *
 * \return the number of hits still in q, or 0 if q is NULL
 */
size_t
kd_pqsize(const kd_pqueue *q)
{
    return q ? q->size - 1 : 0;
}


/*!
 * \brief remove the nearest hit from a queue
 *
 * The hits of an unordered queue come out in no particular order.
 *
 * \param q a queue returned by a search
 *
 * \param hit set to the hit removed, which the caller frees with
 * free()
 *
 * \return 1 if a hit was removed, or 0 if q is NULL or empty
 */
int
kd_pqremove_min(kd_pqueue *q, struct kd_hit **hit)
{
    if (!q || q->size == 1)
        return 0;
    if (!q->ordered) {
        *hit = q->d[--q->size];
        return 1;
    }
    *hit = q->d[1];
    q->d[1] = q->d[--q->size];
    trickle_down(q, 1);
    return 1;
}


/*!
 * \brief remove the farthest hit from a queue
 *
 * The hits of an unordered queue come out in no particular order.
 *
 * \param q a queue returned by a search
 *
 * \param hit set to the hit removed, which the caller frees with
 * free()
 *
 * \return 1 if a hit was removed, or 0 if q is NULL or empty
 */
int
kd_pqremove_max(kd_pqueue *q, struct kd_hit **hit)
{
    size_t i;

    if (!q || q->size == 1)
        return 0;
    if (!q->ordered) {
        *hit = q->d[--q->size];
        return 1;
    }
    i = get_max_index(q);
    *hit = q->d[i];
    q->d[i] = q->d[--q->size];
    trickle_down(q, i);
    return 1;
}


/*!
 * \brief look at the nearest hit of a queue without removing it
 *
 * \param q a queue returned by a search
 *
 * \param hit set to the hit, which stays in the queue
 *
 * \return 1 if q has a hit, or 0 if q is NULL or empty
 */
int
kd_pqpeek_min(const kd_pqueue *q, struct kd_hit **hit)
{
    if (!q || q->size == 1)
        return 0;
    *hit = q->d[q->ordered ? 1 : q->size - 1];
    return 1;
}


/*!
 * \brief look at the farthest hit of a queue without removing it
 *
 * \param q a queue returned by a search
 *
 * \param hit set to the hit, which stays in the queue
 *
 * \return 1 if q has a hit, or 0 if q is NULL or empty
 */
int
kd_pqpeek_max(const kd_pqueue *q, struct kd_hit **hit)
{
    if (!q || q->size == 1)
        return 0;
    *hit = q->d[q->ordered ? get_max_index(q) : q->size - 1];
    return 1;
}


/*!
 * \brief free a queue and the hits still in it
 *
 * \param q a queue returned by a search, or NULL. Hits already taken
 * out are the caller's to free.
 */
void
kd_pqfree(kd_pqueue *q)
{
    size_t i;

    if (!q)
        return;
    for(i = 1; i < q->size; i++)
        free(q->d[i]);
    free(q->d);
    free(q);
}
