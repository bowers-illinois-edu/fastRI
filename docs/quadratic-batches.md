# Batch sizes for the quadratic on Koelsch

For the two-sided prototype we draw 10,000 random assignments in
batches of 128. We use C++ to compute the covariance and to evaluate
the quadratic. We send all 10,001 rows of exact sums to C++ together,
including the observed assignment in the first row.

In `joint_minp()` we set `cpp_cov = TRUE` and `cpp_eval = TRUE`.
We keep `batch_size = 128L` and `eval_batch = NULL`. The two switches
default to `FALSE` so we can still reproduce the R reference.

With the [benchmark environment](../dev/riposte-sums/README.md#four-ways-to-compute-the-quadratic-statistic)
and saved outcomes, this command uses the selected settings.

```sh
out=$(mktemp -d)
Rscript --vanilla dev/riposte-sums/joint-timing.R both 5000 digits15 10000 901 "$out"
```

On Koelsch I reproduced the saved result for seed 901 exactly,
including the combined p-value of 0.770023 rounded to six places.
I chose the transfer size using the comparisons below.

## Time and peak memory for 10,000 draws

I used 5,000 units and treated 25 in each block of 50. I included the
observed assignment once before the 10,000 draws. For example, at
128 rows per transfer we send $78 \times 128 + 17 = 10{,}001$ rows
in 79 calls. We compute p-values only after joining all the results.

The table gives medians over three seeds. I timed the full two-sided
test from the recorded outcomes through the combined p-value. I
measured peak resident memory for the whole R process, including
startup, warmup and saving the results.

| Rows per transfer | 15 significant digits, seconds | Peak MiB | 2 decimal places, seconds | Peak MiB |
|---|---:|---:|---:|---:|
| All 10,001 | 4.52 | 197.6 | 2.39 | 137.7 |
| 2,048 | 4.73 | 198.1 | 2.54 | 138.5 |
| 512 | 5.14 | 194.0 | 2.80 | 138.1 |
| 128 | 6.66 | 188.8 | 3.70 | 130.0 |

For each smaller batch size I compared times with the same seed and
outcome precision. Smaller batches took longer in all
$3 \times 3 \times 2 = 18$ comparisons. With 128 rows per call,
we saved about 9 MiB at 15 significant digits but added about two
seconds. At 1,000 draws we saved less than 1 MiB at best.

R still holds every signed sum. For each call R selects rows and
converts the weights again. R also keeps each batch of quadratic
values until it joins them. I did not measure those steps separately.
The eight-draw warmup fits in one call, so I timed the first split
and reassembly. We still need laptop measurements to know whether
smaller transfers would reduce the [earlier increase in laptop
memory](quadratic-cpp-results.md#peak-memory).

## Ties and p-values

The [tests](../dev/riposte-sums/test-quadratic-batches.R) include
four pairs with 16 possible assignments. The observed assignment
and its complement tie in the quadratic. I put them in the first
and last batches. Two assignments gave larger values, so the
quadratic mid-p was $(2 + 2/2)/16 = 3/16$. The combined p-value
was $6/16$. Without the quadratic it would have been 1.

At 10,000 draws I ran four versions with two recording precisions
and three seeds. At 1,000 draws I omitted 2,048 because all 1,001
rows fit in one call. In all $4 \times 2 \times 3 + 3 \times 2
\times 3 = 42$ runs I reproduced every signed sum, quadratic value,
component p-value, combined p-value and final random number state
from the earlier comparison. The [replication files](../dev/riposte-sums/README.md#batch-sizes-for-the-quadratic-on-koelsch)
include the results for each seed.
