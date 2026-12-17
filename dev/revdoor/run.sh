#!/usr/bin/env bash
# From the repository root, use a scratch directory with the pinned header.
set -euo pipefail
export REVDOOR_DIR="${1:?header directory required}"
machine="${2:?machine name required}"
export PKG_CXXFLAGS=-O2 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out="$REVDOOR_DIR/$machine.csv"
if [[ -e "$out" ]]; then
  echo "Choose a new output name. $out already exists." >&2
  exit 1
fi
echo "e2980cb9c541860b799974a1215d90cd06672549643f44dc5e9ab45746dd9f14  $REVDOOR_DIR/revdoor.hpp" |
  shasum -a 256 -c -
# Build the cached library here, outside the measured processes.
Rscript --vanilla dev/revdoor/test-exact.R
echo "machine,package,engine,n,m,trial,assignments,p,seconds,before_mib,peak_mib" > "$out"
for trial in 1 2 3; do
  engines=(native revdoor)
  if [[ "$trial" == 2 ]]; then
    engines=(revdoor native)
  fi
  for design in "16 8" "20 8" "20 10"; do
    read -r n m <<< "$design"
    for package in RIQITE CMRSS; do
      for engine in "${engines[@]}"; do
        Rscript --vanilla dev/revdoor/measure.R "$machine" "$package" "$engine" \
          "$n" "$m" "$trial" | tee -a "$out"
      done
    done
  done
done
