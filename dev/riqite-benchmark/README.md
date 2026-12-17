# Memory and time for a RIQITE analysis

We held the outcomes and observed assignment fixed. Unit numbers ran
from 1 to 1,000. The outcome was the square root of the unit number and
the 500 even-numbered units received treatment. For inference we drew
500 units uniformly without replacement for each independent assignment.
This example exercises the code at a nonzero tail probability. It does
not measure how often the test rejects a true hypothesis.

We used Stephenson scores with parameter 10. We computed the null rank
sums once, then supplied them to both RIQITE functions. We tested whether
the largest individual effect was at most zero with `pval_quantile()`.
With `ci_quantile()` we obtained all 1,000 lower confidence limits at
the 95 percent level.

## What changed

- In `native`, RIQITE's `null_dist()` generated the full assignment matrix.
- In `split`, we called that same function repeatedly for 1,000 draws at
  a time and joined the sums with RIQITE's method for whole numbers.
- In `fastperm`, fastperm generated each batch with its default of
  1,000,000 / 1,000 = 1,000 draws. We supplied each matrix to
  `null_dist()` and joined the sums as in `split`.

All three used RIQITE's whole-number arithmetic. The first two show
what batching alone changes. The last two compare generators at the
same batch size. The scripts leave the installed packages unchanged.

## Reproduction

The runs used Koelsch, R 4.6.1 on Linux and RIQITE 1.0.2 from
`9fb3074c022c9937b2207caf4ced769e716065ee`. From the fastperm root
on Linux with GNU utilities and that RIQITE installed, these commands
run the comparisons and validate the results.

```sh
bash dev/riqite-benchmark/run.sh
Rscript --vanilla dev/riqite-benchmark/summarize.R
```

The script needs a fresh runs directory. The full matrix alone needs
1,000 x 1,000,000 x 8 bytes = 8 GB at the largest setting. Additional
copies and temporary objects require more memory. To inspect the saved
measurements without running the jobs, use the following commands.

```sh
cd dev/riqite-benchmark
Rscript --vanilla summarize.R
```

Each job ran in a fresh R process with one OpenBLAS thread. We ran the
three methods concurrently for each draw count and seed. Elapsed seconds
include scoring, drawing, the test and the limits. They exclude loading
packages and computing checksums. Peak resident memory includes startup
and package loading. We read the Linux process high-water mark before
computing checksums and report MiB (1,048,576 bytes).

Each row in results.csv records one run. The summary script compares
the p-values and MD5 checksums of the ordered sums, lower limits and
final random-number states within each seed and draw count. It reports
median times, time ranges and median and maximum peak memory.

## Laptop comparison

I used a 36 GiB arm64 Mac, R 4.6.2 and Python 3. The sibling RIQITE
checkout was at the same commit as the Koelsch run. The commands below
use a temporary library because the system library had RIQITE 1.0.

```sh
lib=$(mktemp -d)
R CMD INSTALL -l "$lib" ../RIQITE
R_LIBS="$lib" python3 dev/riqite-benchmark/laptop.py > dev/riqite-benchmark/laptop.csv
(cd dev/riqite-benchmark && Rscript --vanilla summarize.R --laptop)
```

The laptop script runs each method separately. It rotates which method
runs first over seeds 701, 702 and 703. The historical name fastperm
in the CSV files means fastRI's pure R complete_randomization_batches().
We used the same analysis.R as on Koelsch. The laptop runs used 1,000
and 10,000 draws. At 1,000 draws all three methods used one batch.

On macOS the parent reads the peak resident memory of each R process
from wait4 after that process exits. This includes checksums. On Linux
we read peak memory before checksums. The two machines also differ in
how many jobs ran at once. Compare methods within each machine.
