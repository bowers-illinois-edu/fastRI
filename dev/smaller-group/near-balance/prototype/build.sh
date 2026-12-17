# Run in a new work directory with the same archive for both libraries.
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PKG_CXXFLAGS=-O2 TESTTHAT_EDITION=3
mkdir current smaller smaller/lib
archive=fastRI_0.0.0.9005.tar.gz
R CMD INSTALL --preclean --library="$PWD/current" "$archive"
tar -xzf "$archive"
(cd fastRI && patch -p1 < ../unequal.patch)
R CMD INSTALL --preclean --library="$PWD/smaller/lib" fastRI
export R_LIBS="$PWD/smaller/lib"
Rscript --vanilla -e '
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path(Sys.getenv("R_LIBS"), "fastRI")))
print(R.version.string)
print(packageVersion("fastRI"))
print(packageVersion("libcoin"))
print(packageVersion("testthat"))'
Rscript --vanilla test-unequal.R
echo "finished tests"
