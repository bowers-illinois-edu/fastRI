# Choosing samplers above 2,048 units

We [specified the comparison](protocol.md) and saved predictions
for both computers before measuring times on either. For each of
12 designs with one stratum we requested labels, one treated sum
and three treated sums. Each request used 10,000 assignments.
We used the [same private build, seeds and checks](../boundary/README.md)
as in the study at 1,025 units. We timed the three methods separately.
We did not time the predictions or compute p-values.

## Check the saved results

From this directory run

```sh
set -e
shasum -a 256 -c protocol.sha256
shasum -a 256 -c predictions.sha256
shasum -a 256 -c results.sha256
TESTTHAT_EDITION=3 Rscript --vanilla test-distance.R
Rscript --vanilla report.R
```

In scores.csv, direct, eighths and fair give median seconds for direct
selection, initial marks with probability 3/8 and initial marks with
probability 1/2. We compare the prediction (pick), the earlier winner
(previous) and the 32% and 43% cutoffs (fixed). Each ratio divides
the median time for that choice by the smallest of the three medians.
Positive ms_saved gives the milliseconds we saved by using the
prediction instead of the earlier winner.

## Collect new times

On each machine follow [the build instructions](../boundary/README.md)
through the command that runs build.sh. In the same Bash or zsh shell,
use a fresh directory within that build.

```sh
mkdir distance
cd distance
ln -s ../private private
cp ../build.log .
cp "$base"/distance/{distance.R,freeze.R,test-distance.R,time.sh,report.R} .
cp "$base"/boundary/{boundary.R,run-boundary.R,comparison.csv} .
cp "$base"/strata/study.R .
cp "$base"/range/analysis.R analysis-range.R
cp "$base"/2048/initial-medians.csv .
TESTTHAT_EDITION=3 Rscript --vanilla test-distance.R
```

On one machine generate predictions from the two earlier studies.

```sh
Rscript --vanilla freeze.R
shasum -a 256 predictions.csv > predictions.sha256
```

Copy both prediction files to the other machine. On both machines
verify the digest before starting either run.

```sh
shasum -a 256 -c predictions.sha256
```

On each machine run

```sh
sh time.sh "$(cut -d' ' -f1 predictions.sha256)" > timing.log 2>&1
grep '^finished' timing.log
```

Save results.csv from each machine as laptop.csv or koelsch.csv in
one of the new directories. In that directory run

```sh
shasum -a 256 -c predictions.sha256
Rscript --vanilla report.R
```

We check agreement across tasks within each machine. We also compare
hashes of the ordered results and final R random states across machines.
We expect timings to vary across runs.

