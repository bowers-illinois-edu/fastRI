# Does reusing the list of units preserve the draws?

We changed one part of `cpp_smaller` in an isolated copy of fastRI
0.0.0.9006. The public sampler fills the list with consecutive unit
numbers before every partial shuffle. In the private copy we fill it
once per call to C++. After each stratum we restore the positions
we changed. The [example with six units](../../docs/reuse-units.md)
shows how we save the positions in the list itself. We still ask R
for exactly the same sequence of choices.

## Reproduction

We used R 4.6.2 on the laptop and Koelsch. We need Python 3,
testthat, digest, a C++ compiler and the R build tools. On Koelsch
we activated mambaR461 and exported `PKG_CXXFLAGS=-O2`. On each
machine we started at the package root in Bash or zsh.

```sh
set -eo pipefail
t=$(mktemp -d)
mkdir "$t/fastRI" "$t/experiment"
tar -cf - DESCRIPTION NAMESPACE LICENSE R man src/*.h src/*.cpp |
  tar -xf - -C "$t/fastRI"
# Restore the pre-optimization sampler in the scratch copy only.
patch -d "$t/fastRI" -p1 < dev/reuse-units/baseline.patch
cp dev/reuse-units/{*.R,*.py,*.sh,*.cpp,*.h} dev/sparse-sampling/worker.R "$t/experiment"
cd "$t/experiment"
sh check.sh >check.log 2>&1
python3 run.py >run.log 2>&1
grep '^finished' run.log
```

We copied the same source archive to both computers. In `private.py`
we change only the scratch copy. We require each source fragment
we replace to occur exactly once. We can inspect the result with
`diff -u ../fastRI/src/assignment_batch.cpp ../private/src/assignment_batch.cpp`
from the experiment directory. The shared library checksums in each
machine's results must differ between the two builds.

We run `test-pool.R` against the C++ functions in `reuse_pool.h`.
We specify every ordered triple of positions for three selections
from six units. We check the selected and remaining units.
We also check all nine slots in a wider list after restoration.
This includes selecting a position twice and selecting the last
available slot. In `test-streams.R` we compare the draws with
`sample.int()` and the original package. These checks include
the next random numbers and changing batch size. We also check
a treated majority where subtracting the control scores from a
rounded total could change the p-value.

## Measurements

We use the [same worker](../sparse-sampling/worker.R) as in the
[earlier comparison](../sparse-sampling/README.md). We time returning
integer assignment matrices in batches of 100 separately from
computing the inclusive upper-tail p-value for the treated rank
sum. For the test we request 1,000 or 10,000 sums in one
call to `sample_rank_sums()`. We compute the scores before timing.
Both methods use R's Mersenne-Twister and Rejection settings.

For each design, task and assignment count we use four seeds.
We alternate which build goes first. We time the builds consecutively
within each seed using one numerical thread per process. We start a
fresh R process for each timing. After three short warmups we
repeat the call with the same seed and record average seconds per
call. We use the same number of repetitions in each comparison.
Each process peak includes startup, warmups, repetitions and saving
the result. We run verification separately.

We compare the final RNG state of the last timed repetition with
a replay. We discard the timed label matrices. The SHA-256 hashes
of the ordered labels come from the replays. We compare every
treated sum from the final timed repetition with the cross product
of scores and replayed labels. We check the number of ties and
the inclusive upper tail against the observed sum. We use
`(1 + hits) / (1 + B)` for B random assignments.

## Summaries

We copy `results.csv` from each machine to `laptop.csv` and
`koelsch.csv` here. We run `Rscript --vanilla report.R` in
`dev/reuse-units`. We compare the ordered labels, RNG states,
ties and p-values across builds and machines. We also compare
the seven common designs and first three seeds against the
[earlier baseline](../sparse-sampling/laptop.csv).

In `paired.csv` we give seconds per call for each seed and the
difference in milliseconds. In `summary.csv` we give median times
in milliseconds and median process peaks in MiB. We divide the
baseline median time by the median with reuse. We count the seeds
where reuse took less time in `faster`. We give the smallest and
largest time savings across the four seeds in milliseconds.
Negative savings mean that reuse took longer.

## Laptop memory follow-up

Three laptop processes returning labels with reuse peaked above
the highest baseline peak. We reran both affected combinations
of design and draw count with both builds and all four seeds.
We kept these measurements in memory-repeat.csv. They do not
enter the timing summaries. We then used Rprofmem in new
processes to count R allocations with compiled_draw on the call
stack. In profile.txt the columns are the log name, allocation
count and total allocated bytes over all calls including warmups.
The process peak and cumulative allocations measure different
quantities. We cannot explain the variation in process peaks
from the allocation totals.

To repeat this check on the laptop after the main experiment,
we run the following in the scratch experiment directory with
the same libraries and results.csv.

```sh
sh repeat-memory.sh
```
