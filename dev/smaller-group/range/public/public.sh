# From a fresh directory with the package copy in auto/ and the existing
# dev/smaller-group/timing/{run.py,worker.R} here, with worker.R renamed base.R.
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PKG_CXXFLAGS=-O2 TESTTHAT_EDITION=3
mkdir current
R CMD INSTALL --preclean --library="$PWD/current" auto
export R_LIBS="$PWD/current"
Rscript --vanilla -e '
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path(Sys.getenv("R_LIBS"), "fastRI")))
print(R.version.string)
print(packageVersion("fastRI"))
print(packageVersion("libcoin"))
x <- testthat::test_dir("auto/tests/testthat", package = "fastRI",
                        load_package = "installed", reporter = "summary",
                        stop_on_failure = TRUE)
print(colSums(as.data.frame(x)[c("passed","failed","error","warning","skipped")]))'
# Each mixed design repeats the same seven allocations twenty times.
sed -e 's/^# Each 500-unit.*/# Each group of 500 includes a pair and six larger strata./' \
    -e 's/^widths <- c(3L,.*/widths <- c(2L, 57L, 61L, 100L, 80L, 100L, 100L)/' \
    -e 's/^counts <- c(1L,.*/counts <- c(1L, 26L, 33L, 45L, 64L, 55L, 40L)/' \
    -e 's/^sampler <- if (npairs > 0).*/sampler <- method/' \
    -e 's/counts <- 9L \* n \/ 10L/counts <- as.integer(Sys.getenv("TREATED"))/' \
    -e '/^block <- factor/i\
stopifnot(sum(counts) == as.integer(Sys.getenv("TREATED")))
' base.R > worker.R
python3 public.py
echo "finished public timings"
