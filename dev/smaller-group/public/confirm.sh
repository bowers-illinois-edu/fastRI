set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PKG_CXXFLAGS=-O2
mkdir smaller
sh dev/smaller-group/build.sh "$PWD/smaller"
R_LIBS="$PWD/smaller/lib" Rscript --vanilla dev/smaller-group/test-smaller-group.R
sed 's/^sampler <- method$/sampler <- if (method == "smaller") { "cpp" } else { method }/' ../worker.R > worker.R
sed -e 's/design, name = "other", "confirm.csv"/design, name = "complete", "repeat.csv"/' \
    -e 's/"current", "smaller", "libcoin"/"cpp_smaller", "smaller", "libcoin"/' \
    -e 's/seeds = (902, 903)/seeds = range(901, 907)/' \
    -e 's/method, design, 100000,/method, design, 10000,/' ../confirm.py > trial.py
ln -s ../current current
cp ../run.py .
python3 trial.py
echo "finished complete comparison"
