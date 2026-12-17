# Choosing a row with 15 random bits

This private experiment uses [Lemire's Algorithm 5](https://arxiv.org/abs/1805.10941v5).
See [the arithmetic](../../../docs/integer-draws.md) and
[the measurements](../../../docs/integer-timing.md).

We used the source of fastRI 0.0.0.9006 on both machines. The script
build.sh installs the current package in baseline and a temporary
modified copy in candidate. In the copy we change row selection in
the shrinking pool and in the correction of initial marks. The
private copy uses the same sampler names but can produce different
draws with the same seed. Keep both copies in the temporary directory.

## Reproduction

From the fastRI root in Bash or zsh on each machine run

```sh
set -eu
root="$PWD"
dev="$root/dev/storage-and-draws"
work=$(mktemp -d)
cd "$work"
tar --exclude='*.o' --exclude='*.so' -cf source.tar -C "$root" DESCRIPTION NAMESPACE LICENSE R src man
cp "$dev"/integers/{row15.h,probe.cpp,build.sh,test-integers.R,time.R,time.sh,report.R} .
cp "$dev"/strata/{study.R,run.R} .
sh build.sh >build.log 2>&1
grep '^finished tests' build.log
sh time.sh >timing.log 2>&1
grep '^finished timings' timing.log
echo "$work"
```

For our two runs we copied the same source.tar to Koelsch.
We used R 4.6.2 and the mambaR461 environment on Koelsch.
We used one thread per numerical library. We ran both builds on
each machine in separate R processes. We used the current build
first with seeds 901 and 903. We reversed the order with seed 902.
Within each seed we used the same randomized design order.

We timed the [existing upper-tail test](../strata/study.R) with
10,000 assignments using cpp_rule. We reused the [timer](../strata/run.R).
We included score preparation, drawing assignments, computing the
treated sums and computing the p-value including ties. We excluded
compilation, warmup, garbage collection before each call and verification.
The mixed design is the earlier study's interleaved interior design.

## Compare machines

Copy the two times.csv files as laptop.csv and koelsch.csv into the
same temporary directory as report.R. Run the following command there
or from this directory to regenerate summary.csv from our saved files.

```sh
Rscript --vanilla report.R
```

In summary.csv, old and new give median elapsed seconds across seeds.
The suffix _cpu indicates processor seconds. We divide the new median
by the old median for each ratio. The column faster counts seeds for
which we observed a shorter elapsed time with the candidate.

We check the hashes of the ordered sums and final R random states
across machines within each build. We also compare the builds at 2,048
rows with 40% or 45% treated because the conversion never changes there.
We compare exact tail counts across machines. In one CSV row the
printed p-values differed by one in the last decimal place. We check
them against the same fraction before comparing recomputed p-values.

