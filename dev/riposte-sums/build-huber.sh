#!/bin/sh
# Keep the experimental DLL and object files out of the package tree.
set -eu
: "${HUBER_WORK:?Set HUBER_WORK to a private working directory}"
: "${GMP_PREFIX:?Set GMP_PREFIX to the directory containing include/gmpxx.h}"
cp dev/riposte-sums/huber.cpp dev/riposte-sums/quadratic.cpp src/assignment_batch.cpp src/draw_output.h "$HUBER_WORK/"
cd "$HUBER_WORK"
export PKG_CPPFLAGS="-I$GMP_PREFIX/include"
export PKG_CXXFLAGS=-O2
export PKG_LIBS="-L$GMP_PREFIX/lib -Wl,-rpath,$GMP_PREFIX/lib -lgmpxx -lgmp"
R CMD SHLIB --preclean huber.cpp quadratic.cpp
