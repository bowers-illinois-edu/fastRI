set -eu
mkdir ../repeat
cp check.log worker.R ../repeat
sed -e '/^                    for build in builds/i\
                    if task != "labels" or (design, size) not in [("820_4", 10000), ("2049_1229", 1000)]:\
                        continue
' -e '/^subprocess.run(.*test-results.R/d' run.py > ../repeat/run.py
(cd ../repeat && python3 run.py >run.log 2>&1)
cp ../repeat/results.csv memory-repeat.csv
Rscript --vanilla test-memory-repeat.R

set -eu
for build in baseline reuse; do
  for design in 820_4 2049_1229; do
    size=10000
    if [ "$design" = 2049_1229 ]; then size=1000; fi
    for seed in 901 902 903 904; do
      filebase="$design-$seed-$build"
      R_LIBS="$PWD/../$build" Rscript --vanilla -e '
        Rprofmem(paste0(commandArgs(TRUE)[7], ".log"))
        source("worker.R")
        Rprofmem(NULL)
      ' measure "$design" "$build" "$size" "$seed" labels "$filebase.rds"
      awk '/"compiled_draw"/ && $1 ~ /^[0-9]+$/ {n++; bytes += $1} END {print FILENAME,n,bytes}' "$filebase.rds.log"
    done
  done
done >profile.txt
cat profile.txt
