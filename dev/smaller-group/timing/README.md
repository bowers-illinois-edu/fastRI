# Timing the private C++ sampler

We measured elapsed seconds and peak resident memory for each task in
a fresh R process. The two fastRI builds differ only by
[the patch](../smaller.patch). The sources of both samplers matched
across the two machines. We used R 4.6.2, libcoin 1.0-13 and fastRI
0.0.0.9005 on both. We used Apple clang 21 on the laptop and GCC 15.3
on Koelsch. We verified the same compiler flags including `-O2` for
both builds on each machine.

## How to repeat the comparison

The public sampler sources match commit `4575757`. The checkout we
timed also included [changes to the saddlepoint approximations](../../../docs/numeric-block-labels.md#using-the-same-strata-in-the-approximations).
The [timing script](worker.R) calls none of those functions.
We extract the package from that commit below so later changes
to the sampler cannot affect this comparison. We use the benchmark
files in this directory for both builds. We used the existing R
environment on each machine (`mambaR461` on Koelsch), a Unix shell,
patch, Python 3, testthat, libcoin and the R build tools.

From the fastRI root the following commands prepare a fresh directory
on each machine. The script `setup.sh` installs the current package
into `current` and the private build into `smaller/lib` there.
It runs the [reviewed tests](../test-smaller-group.R) on the latter.

```sh
set -eu
work=$(mktemp -d)
mkdir -p "$work/package/src" "$work/package/dev/smaller-group"
git archive 4575757 R man DESCRIPTION NAMESPACE LICENSE src | tar -x -C "$work/package"
cp dev/smaller-group/build.sh dev/smaller-group/smaller.patch \
   dev/smaller-group/test-smaller-group.R "$work/package/dev/smaller-group/"
cp dev/smaller-group/timing/*.sh dev/smaller-group/timing/run.py \
   dev/smaller-group/timing/worker.R dev/smaller-group/timing/confirm.py "$work/"
cd "$work"
sh setup.sh >setup.log 2>&1
sh timings.sh >timing.log 2>&1
python3 confirm.py >confirm.log 2>&1
python3 confirm.py pairs >pair.log 2>&1
echo "$work"
```

Each run produces `large.csv`, `repeat.csv`, `confirm.csv` and `pairs.csv`.
We copied those files here with a `laptop-` or `koelsch-` prefix.
From this directory, `python3 summarize.py` verifies the two sets
of results and writes [summary.csv](summary.csv). The columns
`median_peak_mib` and `max_peak_mib` give the median and maximum
process peaks in MiB across runs.

## Study designs

We reused [the previous benchmark](../../pair-benchmark/README.md).
For the study without pairs (`other`), we repeated groups of 500
units. Within each group we treated 1 of 3, 2 of 3, 12 of 56,
19 of 57, 29 of 58, 10 of 100, 90 of 100 and 87 of 123. We only
changed how we sampled the last two strata. For `mixed`, we put
half the units in pairs and used the same groups for the rest.
For `pairs`, we put everyone in pairs. For `complete`, we treated
90% of the units in one stratum.

We used 1,000 and 10,000 assignments for every design. We used
seeds 901 through 903 for 10,000 units. At 100,000 units we ran
the two stratified designs `other` and `mixed` with seed 901.
We repeated the full test without pairs with seeds 902 and 903.
After seeing different timings for the two builds on pairs alone,
we added a second comparison on 100,000 units in pairs. We repeated
the full test with the two fastRI builds for seeds 901 through 904.
Each build ran first twice at each draw count.
Each set of 1,000 draws reuses the beginning of the longer run
with the same seed. We rotated the method order across seeds.

## What we timed

We ran one R process at a time per machine with one thread for
the numeric libraries. We used `cpp_pairs` in both builds when
the study included pairs and `cpp` otherwise. In earlier results,
the column called prototype corresponds to the current sampler
with pairs. Here, `smaller` always means the private build.

- For `assignments` we generated and discarded batches of treatment
  labels. Both builds returned double matrices of at most one
  million entries (10 columns at 100,000 units).
- For `sums` we computed one treated sum per assignment directly
  in C++. The caller supplied the scores.
- For `test` we computed the observed statistic, sampled sums and
  inclusive upper-tail p-value. We used libcoin only for this task.
  Its time includes its moment calculations. We used scores drawn
  uniformly from the integers from -2 to 2 with seed 63. We kept
  all ties and added the observation once. For $B$ draws with $h$
  sampled sums at least as large as the observed sum, we report
  $(1+h)/(1+B)$. We verified that libcoin returned $h/B$ in
  `native` before making the adjustment.

Each time includes setup for that task. We excluded R startup,
package loading, input generation and verification from elapsed
time. These are three separate measurements. For example, the
full test repeats the work of the sums task. Peak memory includes
the entire process, including startup, verification and file output.
We converted the peak from bytes on macOS and KiB on Linux.

We compared the final random number state across tasks within each
fastRI build. For the two tasks that return sums we also checked
each ordered vector of sums. We compared SHA-256 hashes of the
serialized results across machines and against the earlier timing
files for the unchanged methods. For assignments alone we saved
only the final random number state. The smaller correctness tests
compare individual treatment labels.
