# Timing a difference in sample variances

We time a researcher's R function on the treatment assignments from
fastRI. We compare the public package with the [private build with
one correction loop](../../docs/correction-timing.md). Neither the
statistic nor the p-value code is part of the installed package.

## Four designs

We use the same outcomes as in the earlier experiments. We reset
the seed to 63 and sample with replacement from 2, 1, 0, -1, -2.
We reset the seed again before drawing assignments.

| Design | Units | Treated | Blocks |
|---|---:|---:|---|
| complete | 2,049 | 820 | One |
| pairs | 2,000 | 1,000 | 1,000 pairs |
| mixed | 1,000 | 500 | 250 pairs and the eight blocks below |
| other | 10,000 | 5,000 | 20 repetitions of the eight blocks below |

The [earlier pair study](../pair-benchmark/worker.R) uses blocks of
3, 3, 56, 57, 58, 100, 100 and 123 units. The treated counts are
1, 2, 12, 19, 29, 10, 90 and 87. We kept the 10,000-unit study
without pairs. We used smaller studies with pairs to limit time
in the R sampler. Compare methods within a design.

## What we time

In both tasks we construct the generator and request integer labels
in batches of 100. We discard the labels after each batch. In test
we also compute the observed statistic, call the same R function
on each column and compute the inclusive upper-tail p-value. We
save one number per assignment to check afterward. In labels we
discard each batch without computing a statistic.

We use R's Mersenne-Twister and Rejection settings with seeds
901, 902 and 903. The driver runs one R process per combination
of design, method, task and draw count. We rotate which task
comes first. We reverse the order of samplers when we change
the draw count. The order is fixed across seeds at each draw
count. Small differences could reflect changes in machine load.

Elapsed and CPU times exclude startup, a short warmup, garbage
collection before the timed call, saving results and verification.
Process peak memory includes startup, warmup, all three seeds and
saving results. We use the operating system's maximum resident set
size for each process, as in [the label study](../storage-and-draws/run-sampling.py).
Peak memory is not the sum of allocations.

## Checking the p-values

We compute the treated sample variance minus the control sample
variance over all units. We preserve the treated count separately
in each block. For $B$ independent assignments we include ties
and add the observed assignment once. If $H$ drawn statistics
are at least the observed one, we report $(H+1)/(B+1)$.

We use an absolute tolerance of $10^{-13}$ for these designs only.
For a group of size $m$ with integer outcomes, the sample variance
has integer numerator $m\sum y_i^2-(\sum y_i)^2$ and denominator
$m(m-1)$. In the balanced studies the two denominators agree.
In the unbalanced study their product is
$820(819)1229(1228)$. Even the reciprocal of that product exceeds
the tolerance. We check rounding independently on every draw.

For that check we regenerate the same assignments in a separate
process. We multiply each variance numerator by the other group's
denominator before subtracting. With $k$ controls the absolute
difference between two such scaled statistics is at most
$8(mk)^2$. We check that this is below $2^{53}$ before using R
doubles for the integer arithmetic. We verify block counts, the
ordered comparisons with the observation, ties, hits and final
random states. We also compare hashes of ordered classifications
and the first ten assignments between machines. Different samplers
can draw different assignments from the same seed.

## Repeat the experiment

Follow the [integer build instructions](../storage-and-draws/integers/README.md)
and [correction build instructions](../storage-and-draws/corrections/README.md)
through the build steps only. From the corrections working directory
with the baseline and switch libraries, run the following in Bash or
zsh. Use the same source archive on both machines.

```sh
set -eu
mkdir variance
cd variance
cp "$root"/dev/variance-benchmark/{*.R,*.sh,run.py} .
sh start.sh >run.log 2>&1
grep '^finished' run.log
```

The worker checks the loaded library path. Only private uses the
switch library with cpp_rule. We use one numerical thread per
process. We used R 4.6.2 on both machines.

Copy results.csv from each machine to laptop.csv or koelsch.csv
in a common directory with report.R. Run this command there or
from this directory to reproduce the archived summaries.

```sh
Rscript --vanilla report.R
```

In summary.csv times are medians in milliseconds. The two peak
columns give MiB for the labels and test processes. In comparisons.csv
we subtract the time for the public cpp_rule from each sampler's
time. Negative differences mean the other sampler took less time.

## A tie in the paired study

We found this example after timing the laptop. From the variance
working directory run

```sh
R_LIBS="$PWD/../baseline" Rscript --vanilla test-tie-example.R
```

We used public cpp_rule with seed 902. Each arm contains 1,000
units. For the observed assignment and draw 4,142 the treated
outcomes sum to 105 and their squares sum to 1,975. For controls
the corresponding sums are -26 and 2,032. Both differences of
sample variances are therefore

$$
\frac{(1000)(1975-2032)-105^2+(-26)^2}{1000(999)}
=\frac{-67349}{999000}.
$$

See [the recorded output](tie-laptop.txt). On the laptop under
R 4.6.2, R returned a slightly smaller statistic for the draw.
With a plain `>=` we obtained $8113/10001=0.8112$. Including
the tie we obtained $8114/10001=0.8113$. The rounding can differ
across machines. The test requires the tie and the checked
p-value. It does not require R to reproduce the rounding error.

