set -eu
export PKG_CXXFLAGS=-O2 TESTTHAT_EDITION=3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
# source.tar has the package source without build products. Work only on
# fresh copies so neither installation can replace a user's package.
if [ ! -d baseline ]; then
  mkdir original baseline
  tar -xf source.tar -C original
  R CMD INSTALL --preclean --library="$PWD/baseline" original
fi
mkdir modified candidate
tar -xf source.tar -C modified
cp row15.h modified/src/
for file in assignment_batch.cpp fair_labels.h; do
  # Never change how R chooses a subset number, marks or pair bits.
  sed -e '/^#include <R_ext\/Random.h>/a\
#include "row15.h"
' -e 's/static_cast<int>(R_unif_index(left))/row15::draw(left)/' \
    -e 's/static_cast<int>(R_unif_index(n))/row15::draw(n)/' \
    "original/src/$file" > "modified/src/$file"
  test "$(grep -c 'row15::draw(' "modified/src/$file")" = 1
done
R CMD INSTALL --preclean --library="$PWD/candidate" modified
R CMD SHLIB probe.cpp
R_LIBS="$PWD/candidate" Rscript --vanilla test-integers.R
echo "finished tests"
