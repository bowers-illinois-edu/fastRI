# Testing the prediction at 2,049 units

See [the design and scoring rules](protocol.md) and
[the results](../../../docs/sampler-2049.md). We used the same
isolated build and measurement code as in the
[1,024-unit comparison](../boundary/README.md). Two agents reviewed
the new tests before we wrote the prediction code.

## Verify the saved results

From this directory the following commands verify the script and
prediction files. They repeat the arithmetic from the archived
measurements without drawing assignments. The last command
regenerates initial-medians.csv and scores.csv.

```sh
shasum -a 256 -c protocol.sha256
shasum -a 256 -c predictions.sha256
TESTTHAT_EDITION=3 Rscript --vanilla test-predict.R
Rscript --vanilla report.R score
```

For each machine we saved two files of raw times. The first has
$11(3)(3)(3)=297$ rows for 11 designs, three tasks, three methods
and three seeds. The second has $4(3)(3)(3)=108$ rows. Each row
represents 10,000 draws. Times are in seconds. We recorded the
MD5 hashes of the ordered output and final random state. We used
the labels to reconstruct all three sums outside the timed call.

In predictions.csv the columns direct, eighths and fair give
predicted median seconds. In scores.csv they give measured median
seconds. The column pick identifies the saved choice. The columns
ratio, fixed and unchanged give the time relative to the fastest
method when using the prediction, the fixed cutoffs or the fastest
method at 2,048. When two methods tie, we list only the first in
the winner column. We score both as fastest.

## An additional comparison after saving the predictions

We also asked whether using the previous winners at half the
treated counts would have given us different predictions. From this
directory we can compare the two files without using the second
phase at 2,049.

```r
p <- read.csv("predictions.csv")
old <- read.csv("../boundary/comparison.csv")
old$m <- 2 * old$m
x <- merge(p, old, by = c("machine", "task", "m"))
stopifnot(nrow(x) == 24)
table(x$pick, x$winner)
```

## Repeat on two machines

We used the private library built on each machine for the
[earlier study](../boundary/README.md). To make a new one,
follow that study through the command that runs build.sh.
Keep the paths to the repository and the build in root and work.
Use Bash or zsh. The following commands start a new comparison
in a separate directory on each machine.

```sh
set -eo pipefail
base="$root/dev/storage-and-draws"
cd "$work"
run=$(mktemp -d "$PWD/check2048.XXXXXXXX")
cd "$run"
ln -s ../private private
cp ../build.log .
cp "$base"/2048/{predict.R,test-predict.R,phase.sh,report.R} .
cp "$base"/boundary/{run-boundary.R,boundary.R} .
cp "$base"/range/analysis.R analysis-range.R
cp "$base"/strata/study.R .
sh phase.sh initial > initial.log 2>&1
grep '^finished' initial.log
```

On the laptop save its initial/results.csv as laptop-initial.csv.
Copy Koelsch's initial/results.csv to koelsch-initial.csv in the
same directory. Work from this new directory for the following
commands. The save command rejects any additional timing rows
and refuses to replace a prediction file.

```sh
Rscript --vanilla report.R save
shasum -a 256 predictions.csv > predictions.sha256
```

Copy predictions.csv and predictions.sha256 to the new directory
on Koelsch. Verify the files on both machines before timing the
four remaining designs.

```sh
shasum -a 256 -c predictions.sha256
Rscript --vanilla -e 'source("predict.R"); stopifnot(check_saved("predictions.csv"))'
```

After both checks succeed, run the next commands on each machine.
The script repeats the checks before making the held directory.

```sh
sh phase.sh held "$(cut -d' ' -f1 predictions.sha256)" > held.log 2>&1
grep '^finished' held.log
```

On the laptop save held/results.csv as laptop-held.csv and copy
Koelsch's held/results.csv to koelsch-held.csv. Repeat the digest
check before scoring the predictions.

```sh
shasum -a 256 -c predictions.sha256
Rscript --vanilla report.R score
```

The script confirms that the saved predictions agree with the
first measurements. It uses the saved choices to score the new
measurements. Each machine needs its own initial timings for each
task. We would expect different times on another run.
