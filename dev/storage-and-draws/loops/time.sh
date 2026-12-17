set -eu
grep -q '^finished tests' build.log
shasum -a 256 -c libraries.sha256
# Use exactly the previous 22 designs, timed functions, seeds and rotations.
# Retain all the library-path checks, substituting loops for candidate.
sed -e 's/"candidate"/"loops"/g' -e 's|../study.R|../../study.R|' ../time.R > time.R
sed -e 's/candidate/loops/g' -e 's|../run.R|../../run.R|' ../time.sh > rotate.sh
sh rotate.sh
