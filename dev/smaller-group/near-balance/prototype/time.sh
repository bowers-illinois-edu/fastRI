set -eu
grep -q '^finished tests' build.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 fractions.py
Rscript --vanilla verify.R
echo "finished verified timings"
