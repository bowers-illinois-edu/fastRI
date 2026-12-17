# Reproducing the blocked CMRSS comparison

I used R 4.6.2 with fastRI 0.0.0.9005 at `4575757`, CMRSS 0.2.26 at
`44e6cc2`, RIQITE 1.0.2 at `9fb3074` and highs 1.14.0-2. All three
packages came from private copies of the local repositories.
The standalone tests use testthat. The timing script requires Python 3
on macOS or Linux. No package source files change.

## Commands

From the fastRI repository root with those packages available in R,
I used the following commands. The shell variable `machine` is
`laptop` on macOS or `koelsch` on Linux. Each run needs a new output
filename. The CSV files in this directory contain the original runs.

```sh
set -e
machine=laptop
scripts=dev/cmrss-benchmark
out=$(mktemp -d)
echo "$out"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla "$scripts/test-blocked.R"
python3 "$scripts/run-blocked.py" "$out/blocked-$machine.csv"
python3 "$scripts/run-blocked.py" --native "$out/native-$machine.csv"
Rscript --vanilla "$scripts/summarize-blocked.R" "$out" "$machine"
```

I used separate directories for the two Koelsch jobs. They overlapped
on a shared machine. Within each job I ran one R process at a time.
On the laptop I finished the sampler comparison before timing direct
calls to CMRSS. The following command checks the four saved results
for every run across the two machines.

```sh
Rscript --vanilla dev/cmrss-benchmark/summarize-blocked.R dev/cmrss-benchmark laptop koelsch
```

## What we timed

Each process used seed 314 to generate one dataset per design in
`blocked-worker.R`. We added 0.75 to the outcome of each treated unit
after drawing independent standard normal outcomes. We used seeds 601
through 604 for the randomization tests. We tested whether the 60th
smallest effect among all 64 units was at most zero. We calculated
simultaneous 90 percent lower limits for all effects with tolerance
0.01 and the HiGHS integer solver.

- In `native-*.csv` we called `CMRSS::pval_comb_block()` for the two
  treatment labelings, doubled the smaller p-value up to a maximum
  of one and called `CMRSS::com_block_conf_quant_larger(set = "all")`.
- In `blocked-*.csv` we used the same scoring code for both samplers.
  `CMRSS` uses `.generate_Z_chunk_block()`. We used fastRI's
  `cpp_pairs` in the designs with pairs and `cpp` without pairs.
  We alternated which sampler ran first across seeds.
  CMRSS can reuse scores in its direct calls, so we report those
  times separately.
- In `polynomial1` and `stephenson1` we took the maximum after
  combining across blocks. In `polynomial2` we took the maximum
  within each block. We used parameters 2 and 3. CMRSS caps the
  Stephenson parameter at the block size, so both give 2 in pairs.

In each row `elapsed` and `cpu` give elapsed and CPU seconds from
score specification through the test and all lower limits.
`null_seconds` gives elapsed seconds for preparation, sampling and
scoring across the four calls. We left those functions alone in the
direct CMRSS runs, so we have no separate times for them.
`peak_mib` gives the peak resident memory of the entire R process,
including startup and loading packages. Python reads this value
from `os.wait4()` in bytes on macOS and KiB on Linux.

We saved the combined p-value, the number of finite limits and the
limits for the 60th and 64th effects. The tests in `test-blocked.R`
also compare every lower limit and the statistics in draw order
when both calculations use identical assignments. They check that
the code scores each batch before drawing the next. In the timed
runs all 10,000 assignments per call fit in one batch.

## Where CMRSS spent CPU time

I ran the laptop profile separately. Each time I checked the p-value
and every lower limit against the same call without profiling.
R recorded the functions running every 0.005 seconds of CPU time.
The counts overlap when one function calls another.

```sh
for seed in 601 602 603 604; do
  Rscript --vanilla "$scripts/profile-blocked.R" mixed polynomial1 native "$seed" "$out/profile$seed.csv"
done
head -1 "$out/profile601.csv" > "$out/blocked-profile-laptop.csv"
for seed in 601 602 603 604; do
  tail -1 "$out/profile$seed.csv" >> "$out/blocked-profile-laptop.csv"
done
```

## Koelsch repeat

The load changed during the first runs on Koelsch. I repeated the
comparison for polynomial scores combined across blocks first.
I used a single logical CPU for the entire job. Other users could
still share the physical core. I ran direct CMRSS and fastRI one
after the other for each design and seed. I alternated which ran
first. The summary script also checks the saved results from these
runs against the originals when both are in the same directory.

```sh
taskset -c 5 python3 "$scripts/run-blocked.py" --paired "$out/paired-koelsch.csv"
```

## Original timings for all three score choices

Each cell gives the median over four seeds for direct CMRSS followed
by the median with fastRI. We used the same data within each design.
"Across" means that we combined across blocks before taking a maximum.
"Within" means that we took the maximum within each block first.
On Koelsch the two jobs overlapped while the machine was busy.
The [results memo](../../docs/cmrss-blocked.md) gives the back-to-back
repeat for polynomial scores combined across blocks first.

| Design | Scores | Laptop seconds | Laptop peak MiB | Koelsch seconds | Koelsch peak MiB |
| --- | --- | ---: | ---: | ---: | ---: |
| Pairs | Polynomial, across | 1.05 / 1.05 | 276 / 278 | 8.66 / 8.67 | 258 / 251 |
| Pairs | Polynomial, within | 1.88 / 1.88 | 282 / 291 | 11.13 / 14.62 | 262 / 266 |
| Pairs | Stephenson, across | 1.04 / 1.05 | 276 / 277 | 6.86 / 8.10 | 258 / 250 |
| Mixed | Polynomial, across | 1.34 / 1.34 | 278 / 280 | 8.50 / 6.93 | 262 / 252 |
| Mixed | Polynomial, within | 1.83 / 1.80 | 293 / 288 | 9.71 / 11.77 | 266 / 267 |
| Mixed | Stephenson, across | 1.26 / 1.24 | 278 / 278 | 7.95 / 8.52 | 261 / 251 |
| Larger | Polynomial, across | 1.20 / 1.13 | 284 / 285 | 7.60 / 5.63 | 257 / 254 |
| Larger | Polynomial, within | 1.28 / 1.18 | 275 / 288 | 8.21 / 6.36 | 259 / 266 |
| Larger | Stephenson, across | 1.18 / 1.16 | 281 / 284 | 7.63 / 5.51 | 257 / 254 |

