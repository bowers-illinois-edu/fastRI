set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PKG_CXXFLAGS=-O2
mkdir current
R CMD INSTALL --preclean --library="$PWD/current" fastRI_0.0.0.9005.tar.gz
R_LIBS="$PWD/current" Rscript --vanilla -e 'print(R.version.string); print(packageVersion("fastRI"));print(packageVersion("libcoin"));print(system.file(package="fastRI"))'
for n in 10000 100000; do
  for design in other mixed pairs complete; do
    if [ "$n" = 100000 ] && [ "$design" = complete ]; then
      continue
    fi
    methods='"cpp", "cpp_smaller", "libcoin"'
    if [ "$design" = mixed ] || [ "$design" = pairs ]; then
      methods='"cpp", "cpp_pairs", "cpp_smaller", "libcoin"'
    fi
    echo "$n $design"
    sed -e "s/design, name = \"other\", \"confirm.csv\"/design, name = \"$design\", \"$n-$design.csv\"/" \
        -e "s/\"current\", \"smaller\", \"libcoin\"/$methods/" \
        -e 's/seeds = (902, 903)/seeds = (901, 902, 903)/' \
        -e "s/method, design, 100000,/method, design, $n,/" confirm.py > trial.py
    python3 trial.py
  done
done
echo "finished full tests"
