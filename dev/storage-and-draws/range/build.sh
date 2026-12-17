# Run in a new directory with fastRI_0.0.0.9006.tar.gz and the study files.
set -eu
export PKG_CXXFLAGS=-O2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 TESTTHAT_EDITION=3
archive=fastRI_0.0.0.9006.tar.gz
mkdir current private
R CMD INSTALL --preclean --library="$PWD/current" "$archive"
R_LIBS="$PWD/current" Rscript --vanilla test-range.R --save
tar -xzf "$archive"
(cd fastRI && patch -p1 < ../range.patch)
R CMD INSTALL --preclean --library="$PWD/private" fastRI
export R_LIBS="$PWD/private"
Rscript --vanilla -e '
  stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path("private", "fastRI")))
  print(R.version.string)
  print(packageVersion("fastRI"))
  print(packageVersion("libcoin"))
  print(packageVersion("testthat"))'
Rscript --vanilla test-range.R
echo "finished tests"
