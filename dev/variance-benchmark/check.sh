set -eu
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
R_LIBS="$PWD/../baseline" Rscript --vanilla test-variance.R
R_LIBS="$PWD/../baseline" Rscript --vanilla test-streams.R public
R_LIBS="$PWD/../switch" Rscript --vanilla test-streams.R private
echo "finished tests"
