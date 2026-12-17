set -eu
grep -q '^finished tests' build.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 R_LIBS="$PWD/private"
Rscript --vanilla run.R
