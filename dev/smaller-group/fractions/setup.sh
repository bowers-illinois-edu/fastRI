set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PKG_CXXFLAGS=-O2
mkdir current
R CMD INSTALL --preclean --library="$PWD/current" fastRI_0.0.0.9005.tar.gz
R_LIBS="$PWD/current" Rscript --vanilla -e 'print(R.version.string); print(packageVersion("fastRI"));print(packageVersion("libcoin"));print(system.file(package="fastRI"))'
python3 fractions.py
