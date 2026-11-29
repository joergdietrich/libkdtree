#!/bin/sh
# run_search.sh <test> <point counts...>: runs a search test for both
# metrics, each point count and 1 to 16 threads

test=$1
shift
for metric in cartesian spherical; do
    for threads in 1 2 4 8 16; do
        for points in "$@"; do
            if ! ./$test $metric $points $threads; then
                echo "$test failed for $metric, $points points, $threads threads"
                exit 1
            fi
        done
    done
done
