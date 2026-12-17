set -eu
export PKG_CXXFLAGS=-O2 TESTTHAT_EDITION=3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
grep -q '^finished timings' ../timing.log
ln -s ../baseline baseline
ln -s ../switch switch
mkdir loops modified
tar -xf ../../source.tar -C modified
(cd modified && patch -p1 < ../../corrections.patch)
cp ../policy.h modified/src/
(cd modified && patch -p1 < ../loops.patch)
# Verify this is the same source except for the loop and row helpers.
for f in modified/src/*.cpp modified/src/*.h; do
  case "$f" in
    */fair_labels.h|*/policy.h) continue ;;
  esac
  cmp "$f" "../$f"
done
grep -q 'correct_marks<true>' modified/src/fair_labels.h
grep -q 'correct_marks<false>' modified/src/fair_labels.h
test "$(grep -c 'if (cutoff < 0)' modified/src/fair_labels.h)" -eq 1
if grep -q 'cutoff < 0' modified/src/policy.h; then
  exit 1
fi
R CMD INSTALL --preclean --library="$PWD/loops" modified
for build in baseline switch loops; do
  shasum -a 256 "$build/fastRI/libs/fastRI.so"
done > libraries.sha256
test "$(cut -d' ' -f1 libraries.sha256 | sort -u | wc -l)" -eq 3
cp ../policy.cpp ../reference.R .
cp modified/src/policy.h .
R CMD SHLIB policy.cpp
sed 's|switch/fastRI|loops/fastRI|' ../test-corrections.R >reference-tests.R
R_LIBS="$PWD/loops" Rscript --vanilla test-loops.R
echo "finished tests"
