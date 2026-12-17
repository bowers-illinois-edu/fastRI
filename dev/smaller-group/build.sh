#!/bin/sh
# Run from the fastRI root with a fresh work directory. Copy only
# sources so the experiment cannot reuse or overwrite package objects.
set -eu
work=${1:?Usage: sh dev/smaller-group/build.sh WORK_DIRECTORY}
mkdir "$work/fastRI" "$work/lib"
mkdir "$work/fastRI/src"
cp DESCRIPTION LICENSE NAMESPACE "$work/fastRI/"
cp -R R man "$work/fastRI/"
cp src/*.cpp src/*.h "$work/fastRI/src/"
patch -s -f -F 0 "$work/fastRI/src/assignment_batch.cpp" < dev/smaller-group/smaller.patch
R CMD INSTALL --preclean --library="$work/lib" "$work/fastRI"
