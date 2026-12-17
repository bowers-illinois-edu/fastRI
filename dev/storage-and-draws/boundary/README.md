# Timing assignments near 1,024 units

We used the private [strata build](../strata/README.md) with R 4.6.2.
Both machines used one thread per numerical library. The laptop has
an Apple M3 Max. Koelsch has Intel Xeon E5-2650 v3 processors.
The load average on Koelsch was around 40 at the start.

We drew 10,000 assignments at each of 1,023, 1,024 and 1,025 units
with 320, 330, 410, 440 or 451 treated. We held the number treated
fixed to isolate the change in how R chooses one unit. Each design
has a single stratum. We chose counts near the two cutoffs and at
about 40%. See [the calculations](../../../docs/sampler-hardware.md).

We used seeds 901, 902 and 903 with Mersenne-Twister and Rejection.
For each seed and method we timed three requests separately.

- Return all integer labels in a list of 100 batches of 100 columns.
- Return one sum of scores from -2 through 2.
- Return three sums using those scores, ranks and an indicator for the last unit.

We used the internal generator for labels so all three methods
write consecutive rows. We included preparing the scores in the
calls for sums. We excluded compilation, warmup, garbage collection
before each call and verification. We checked every treated count,
reconstructed all sums from the labels and checked the final random
state across all tasks. These are times for generating assignments
or sums. We did not time computation of p-values.

For each method we report the median elapsed seconds across seeds.
We compared the selected method with the fastest of three methods
timed separately. We counted ties for fastest. We did not time the
public wrapper. The private aliases differ from public sampler names.
Do not install this copy in a regular library.

## Reproduce the runs

In Bash or zsh from the fastRI root, use the following commands on
each machine. On Koelsch we used the mambaR461 environment and a copy
of the restored laptop archive.

```sh
set -eo pipefail
root="$PWD"
base="$root/dev/storage-and-draws"
work=$(mktemp -d)
cd "$work"
# Restore the R and C++ files from before cpp_rule in a temporary copy.
mkdir original
tar --exclude='*.o' --exclude='*.so' --exclude='sampler_choice.h' \
    -cf - -C "$root" DESCRIPTION NAMESPACE LICENSE R src man .Rbuildignore |
  tar -xf - -C original
(cd original && patch -p1 < "$root/dev/storage-and-draws/restore-9006.patch")
R CMD build original
cp "$base"/strata/{study.R,build.sh,strata.patch,test-strata.R} .
cp "$base"/boundary/{boundary.R,test-boundary.R,time-boundary.sh,run-boundary.R} .
cp "$base/range/analysis.R" analysis-range.R
sed -n '/^one_draw <- function/,/^}/p' "$base/range/test-range.R" > reference.R
sh build.sh > build.log 2>&1
sh time-boundary.sh > boundary.log 2>&1
tail -1 boundary.log
echo "$work"
```

The last line of each log should read `finished`. We saved each
results.csv under its machine name. To compare the saved files
without compiling or drawing assignments, run the following from
the fastRI root.

```sh
cd dev/storage-and-draws/boundary
Rscript --vanilla report-boundary.R
Rscript --vanilla compare.R
```

We checked the ordered results and random states across machines
using MD5 hashes of uncompressed version 2 RDS files. The report
writes expected.csv for the two ways of counting work and summary.csv
for the medians. In prediction.csv we used the increase for the
1/2 start with 410 treated to estimate the increase for the 3/8
start at each count. We chose this comparison after seeing the
laptop times. In comparison.csv we estimated the
time for both starts at 1,025 units by adding the change for the
1/2 start at 410 treated times the ratio of expected proposals.
For direct selection we kept the time at 1,024 units. We compared
the fastest predicted method with the measured medians for all
counts except 410. We need new sizes to assess how well this
calculation generalizes.
