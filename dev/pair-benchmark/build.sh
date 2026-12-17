#!/bin/sh
# Run from the fastRI root with a private work directory as argument.
set -eu
work=$1
cp src/assignment_batch.cpp "$work/pairs.cpp"
cp src/draw_output.h "$work/"
patch -s -f -F 0 "$work/pairs.cpp" < dev/pair-benchmark/pairs.patch
(cd "$work" && R CMD SHLIB --preclean pairs.cpp)
