# Run in a fresh directory with the archive and scripts listed in README.md.
set -eu
export TESTTHAT_EDITION=3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PKG_CXXFLAGS=-O2
archive=fastRI_0.0.0.9006.tar.gz
mkdir current prototype
R CMD INSTALL --preclean --library="$PWD/current" "$archive"
tar -xzf "$archive"
(cd fastRI && patch -p1 < ../eighths.patch)
R CMD INSTALL --preclean --library="$PWD/prototype" fastRI
for build in current prototype; do
  export R_LIBS="$PWD/$build"
  Rscript --vanilla -e '
    stopifnot(normalizePath(find.package("fastRI")) ==
              normalizePath(file.path(Sys.getenv("R_LIBS"), "fastRI")))
    print(R.version.string)
    print(packageVersion("fastRI"))
    print(packageVersion("libcoin"))
    print(packageVersion("testthat"))'
  if [ "$build" = current ]; then
    Rscript --vanilla test-unchanged.R --save
  else
    Rscript --vanilla test-unchanged.R
    Rscript --vanilla test-three-bits.R
    Rscript --vanilla test-start.R
  fi
  Rscript --vanilla test-labels.R
done
echo "finished tests"

