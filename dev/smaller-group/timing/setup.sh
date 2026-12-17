#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PKG_CXXFLAGS=-O2
work=$PWD
mkdir current smaller
R CMD INSTALL --preclean --library="$work/current" package
cd package
sh dev/smaller-group/build.sh "$work/smaller"
R_LIBS="$work/smaller/lib" Rscript --vanilla dev/smaller-group/test-smaller-group.R
R_LIBS="$work/current" Rscript --vanilla -e 'print(R.version.string); print(packageVersion("libcoin")); print(packageVersion("fastRI"))'
echo finished
