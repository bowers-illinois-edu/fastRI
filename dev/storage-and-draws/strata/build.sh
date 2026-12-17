set -eu
export PKG_CXXFLAGS=-O2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 TESTTHAT_EDITION=3
mkdir private
tar -xzf fastRI_0.0.0.9006.tar.gz
(cd fastRI && patch -p1 < ../strata.patch)
R CMD INSTALL --preclean --library="$PWD/private" fastRI
export R_LIBS="$PWD/private"
Rscript --vanilla -e '
  stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path("private", "fastRI")))
  print(R.version.string)
  print(packageVersion("fastRI"))
  print(packageVersion("libcoin"))
  print(packageVersion("testthat"))'
Rscript --vanilla test-strata.R
echo "finished tests"
