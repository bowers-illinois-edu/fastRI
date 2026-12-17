# Use the worker and the two libraries from the 49%, 50%, 51% study.
# Run in the work directory after the two builds and tests finish.
set -eu
mkdir range
cp worker.R run.py build.log range/
ln -s ../current range/current
ln -s ../smaller range/smaller
# Rotate all six allocations through every position for each draw count.
sed -e 's/three complete/six complete/' \
    -e 's/^# Each fraction.*/# Each method appears first, second and last twice per allocation./' \
    -e 's/^allocations = .*/counts = (4000, 5500, 4800, 6000, 4500, 5200)\nallocations = [counts[j:] + counts[:j] for j in range(6)]/' \
    -e 's/{4900: 1, 5000: 5, 5100: 9}\[treated\]/counts.index(treated)/' \
    fractions.py > range/fractions.py
sed -e 's/nrow(d) == 108/nrow(d) == 216/' \
    -e '/^for (B in/,$d' verify.R > range/verify.R
cat >> range/verify.R <<'END'
# Only the public sampler selects complementary sets at equal seeds.
for (B in c(1000, 10000)) {
  for (seed in 901:906) {
    for (m in c(4000, 4500, 4800)) {
      few <- read_draws(m, B, seed, "cpp_smaller")
      many <- read_draws(10000 - m, B, seed, "cpp_smaller")
      stopifnot(identical(few[[2]], many[[2]]),
                all(few[[1]] + many[[1]] == sum(scores)))
    }
  }
}
cat("Verified 216 tails and 36 pairs of complementary sequences.\n")
END
sed 's/nrow(runs) == 36/nrow(runs) == 72/' replay.R > range/replay.R
cp time.sh range/
cd range
sh time.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
R_LIBS="$PWD/smaller/lib" Rscript --vanilla replay.R
echo "finished replay"
