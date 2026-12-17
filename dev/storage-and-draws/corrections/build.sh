set -eu
export PKG_CXXFLAGS=-O2 TESTTHAT_EDITION=3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
grep -q '^finished tests' ../build.log
ln -s ../baseline baseline
ln -s ../candidate candidate
mkdir switch modified
tar -xf ../source.tar -C modified
(cd modified && patch -p1 < ../corrections.patch)
cp policy.h modified/src/
R CMD INSTALL --preclean --library="$PWD/switch" modified
R CMD SHLIB policy.cpp
sed -n '/^reference_row <- function/,/^}/p; /^one_assignment <- function/,/^}/p' ../test-integers.R >reference.R
R_LIBS="$PWD/switch" Rscript --vanilla test-corrections.R
echo "finished tests"
