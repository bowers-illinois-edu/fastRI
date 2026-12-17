# Complete CMRSS analysis on synthetic data

For the direct comparison of CMRSS alone, CMRSS using the fastRI
sampler and the full proposal, see [the three timings](three-way.md)
and [results](../../docs/cmrss-three-way.md).
We also timed [all five changes with CMRSS's own sampler](cmrss-sampler.md).

## Public fastRI sampler with 10,000 assignments per call

We used Linux on Koelsch with R 4.6.2, fastRI 0.0.0.9005,
CMRSS 0.2.25 and RIQITE 1.0.2. The tests require testthat.
The benchmark uses internal functions in CMRSS and RIQITE.
With these versions installed, we run the following command from
the fastRI repository root.

```sh
bash dev/cmrss-benchmark/run-public.sh
```

The first line of output gives the new directory for the results.
Each R process uses one thread for matrix multiplication. We time
one process at a time. We start the clock after loading the packages
and generating the data. We stop it when we have the combined test
and all the lower limits. We read peak resident memory from
`/proc/self/status` before saving results. It includes R startup.

In `public-koelsch.csv`, `elapsed` gives seconds for the full analysis.
For the two fastRI methods, `null_seconds` includes score preparation,
sampling, summing, carrying digits and sorting across all four calls.
We left the installed CMRSS calculation untouched, so we have only
the total time for that method.

For each seed, `verify-public.R` compares the saved p-values, bounds
and final random number state from the two fastRI methods. We also
regenerate all four sets of sums outside the timed runs to compare
each sum in draw order. We use `identical()` on the R objects.
The MD5 values identify the saved files. The native CMRSS results
omit the individual one-sided p-values and use different draws.

We report the results in `docs/cmrss-public.md`.

## Reusing endpoint values when computing lower limits

We used the same package versions and data. Both searches use direct
sums. The benchmark needs GNU patch and a copy of the source file
`R/CMRSS_CRE.R` from CMRSS 0.2.25. On Koelsch its SHA-256 was
`0d460ad3bc15829710b35b5ce01092db9994784828a1ac07039f58716fd9aeff`.
Here `saved` is the output directory from `run-public.sh`. We used
these paths relative to the isolated benchmark directory on Koelsch.

```sh
export CMRSS_CRE_SOURCE=../profile-oSYM93Nz/CMRSS/R/CMRSS_CRE.R
saved=../public-runs-Y4y6t7nV
bash dev/cmrss-benchmark/run-endpoints.sh "$saved"
```

In `load-patch.R` we compare the source function with the installed
function. We apply `endpoints.patch` to a temporary copy and compile
the revised function before starting the clock. We do this in every
worker so both versions include the same setup in peak memory.
Only the workers labeled `reuse` use the revised function.

We run the four tests in `test-endpoints.R` and repeat the four tests
in `test-public.R`. Then we time one pair per seed, starting with the
original search for 601 and 603 and the revised search for 602. Each
process computes the combined test and all 500 lower limits. After
timing we compare the saved RDS file byte for byte with the original
direct-sum result for that seed. The script writes
`endpoints-koelsch.csv` only after all six comparisons agree.

The [profile and timings](../../docs/cmrss-profile.md) describe where
CMRSS repeats the calculations and how much time we saved.

## Computing the treated ranks once per hypothesis

We use the environment and saved results from the preceding section.
The following command adds the tests in `test-shared-ranks.R` and
runs the two versions of the analysis in fresh processes.

```sh
bash dev/cmrss-benchmark/run-endpoints.sh "$saved" shared-ranks
```

For this comparison both versions use the endpoint patch. We compile
both patches in each process before timing. We run the original
`min_p_multiple_rank_sum()` for `separate`. For `shared` we use
`shared-ranks.patch` in both the combined test and the confidence
limits. We run `separate` first for seeds 601 and 603 and second for
602. We save `shared-ranks-koelsch.csv` after comparing all six RDS
files byte for byte with the earlier direct-sum results.

We [report the timings](../../docs/cmrss-shared-ranks.md) for the
whole analysis. To repeat the CPU profile for seed 602 we use the
same paths and thread settings in a separate process after timing.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
d=$(mktemp -d "$PWD/profile-XXXXXXXX")
Rscript --vanilla -e "Rprof(\"$d/602.prof\", interval=0.01, event=\"cpu\"); source(\"dev/cmrss-benchmark/public-worker.R\"); Rprof(NULL)" direct 602 "$d" shared
cmp "$d/602-shared.rds" "$saved/602-direct.rds"
grep -c "public_analysis" "$d/602.prof"
grep -c "whole_share_at_least.*com_conf_quant_larger_trt" "$d/602.prof"
grep -c "treated_ranks_under_hypothesis.*com_conf_quant_larger_trt" "$d/602.prof"
grep -c "public_null.*public_analysis" "$d/602.prof"
grep -c "RIQITE::whole_compare.*whole_share_at_least.*com_conf_quant_larger_trt" "$d/602.prof"
```

## Searching sorted whole numbers in C++

We used the package versions and `CMRSS_CRE_SOURCE` above on both
machines. The tests also use gmp. From the fastRI root we ran one
of these commands per machine with Python 3, patch and R's C++ tools.
The optional `--saved` argument points to the earlier direct sums.

```sh
python3 dev/cmrss-benchmark/run-whole-tail.py laptop
python3 dev/cmrss-benchmark/run-whole-tail.py koelsch --saved "$saved"
```

The first line gives the temporary results directory. We compile
`whole-tail.cpp` there with `R CMD SHLIB`. We run the tests for the
search, shared ranks, endpoint reuse and the public sampler before
timing. Both versions load the compiled library and use direct sums,
endpoint reuse and shared ranks. Only `cpp-tail` calls C++ to find
the first null sum at least as large as the observed sum.

We run the R search first for seeds 601 and 603, then second for 602.
For each seed we compare the two RDS files byte for byte. When we
supply `--saved` we also compare with the earlier result for that seed.
We save the [laptop](whole-tail-laptop.csv) and
[Koelsch](whole-tail-koelsch.csv) timings after all comparisons agree.
For these two files we measure peak resident memory with `os.wait4`
over the entire R process, including startup and saving the results.
We time only the combined test and confidence limits.

After timing, we profiled seed 602 on the laptop. Here `runs` is the
directory the Python script printed. We used these commands to count
how often R recorded each function during the analysis.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 WHOLE_TAIL_LIB="$runs/whole-tail.so"
profile=$(mktemp -d)
for label in cpp-tail r-tail; do
  Rscript --vanilla -e '
    gcinfo(TRUE)
    args <- commandArgs(TRUE)
    path <- file.path(args[3], paste0(args[4], ".prof"))
    Rprof(path, interval = 0.01, event = "cpu")
    source("dev/cmrss-benchmark/public-worker.R")
    Rprof(NULL)
    print(gc())
  ' direct 602 "$profile" "$label"
  cmp "$profile/602-$label.rds" "$runs/602-r-tail.rds"
  for fn in public_analysis whole_share_at_least treated_ranks_under_hypothesis whole_sums; do
    grep public_analysis "$profile/$label.prof" | grep -c "$fn"
  done
done
```

## Computing the observed sums together

With the same libraries and `CMRSS_CRE_SOURCE` as above, we run
the following commands on the respective machines.

```sh
python3 dev/cmrss-benchmark/run-whole-tail.py laptop --joint
python3 dev/cmrss-benchmark/run-whole-tail.py koelsch --joint --saved "$saved"
```

Both versions use the public fastRI sampler, reuse endpoints, share
ranks and search the sorted null sums in C++. In `separate-sums` we
construct one indicator of the treated ranks and pass it to
`RIQITE::whole_sums()` once for each score. In `joint-sums` we pass
the ranks directly to C++ once per hypothesis. We add the selected
rows of each score matrix and carry the digits separately for each
score. We still call the same search four times.

The runner applies `joint-observed.patch` after `shared-ranks.patch`
on a temporary copy of the CMRSS source. It loads both versions
before timing. We run `test-joint-observed.R` and all four preceding
test files. We run `joint-sums` first for seed 602 and second for
seeds 601 and 603. We use the same timing, memory measurement and
file comparisons as for the C++ search. The results are in
[joint-observed-laptop.csv](joint-observed-laptop.csv) and
[joint-observed-koelsch.csv](joint-observed-koelsch.csv).

After timing we profiled all three seeds on the laptop. We set
`runs` to the directory printed by the laptop command with `--joint`.
We used the same thread settings as for the preceding profile.

```sh
export WHOLE_TAIL_LIB="$runs/whole-tail.so" JOINT_OBSERVED_LIB="$runs/joint-observed.so"
profile=$(mktemp -d)
echo "$profile"
for seed in 601 602 603; do
  Rscript --vanilla -e '
    args <- commandArgs(TRUE)
    path <- file.path(args[3], paste0(args[2], ".prof"))
    Rprof(path, interval = 0.01, event = "cpu")
    source("dev/cmrss-benchmark/public-worker.R")
    Rprof(NULL)
  ' direct "$seed" "$profile" joint-sums
  cmp "$profile/$seed-joint-sums.rds" "$runs/$seed-joint-sums.rds"
done
for fn in public_analysis treated_ranks_under_hypothesis public_null joint_observed whole_share_at_least sort_treat; do
  echo "$fn"
  grep public_analysis "$profile"/*.prof | grep -c "$fn" || true
done
```

## Reusing the order of the treated units

We used the same environment, seeds and timing procedure as for
the joint sums. Both versions use the joint sums and C++ search.
We ran the six test files, including `test-treated-order.R`, before
timing the full analysis.

```sh
python3 dev/cmrss-benchmark/run-whole-tail.py laptop --order
python3 dev/cmrss-benchmark/run-whole-tail.py koelsch --order --saved "$saved"
```

In `repeat-sort` CMRSS sorts the original outcomes again for each
hypothesis. In `reuse-order` we apply `order-limits.patch` after
`endpoints.patch` and `order-minimum.patch` after `joint-observed.patch`.
We pass the order already computed for each labeling to the function
that ranks the adjusted outcomes. We ran `reuse-order` first for seed
602 and second for seeds 601 and 603.

We repeated the laptop profile above with `runs` set to the new
directory and `reuse-order` in place of `joint-sums` in the Rscript
and cmp commands. We report the [results](../../docs/cmrss-treated-order.md)
with the individual timings for the [laptop](treated-order-laptop.csv)
and [Koelsch](treated-order-koelsch.csv).

## Earlier comparison with 20,000 assignments per call

We randomly assigned 250 of 500 units to treatment and added one to
each treated unit's outcome. We used independent standard normal
outcomes under control. We fixed this data set with seed 314 so only
the random draws for inference changed across repetitions.

We used `cmrss()` to test whether the 475th smallest individual effect
(0.95 x 500 = 475) was at most zero and to compute all 500 lower
confidence limits at the 95 percent level. The combined test used
Stephenson scores with parameters 2, 6, 10 and 30. CMRSS used 20,000
draws for each of four calculations. The test and the limits each
required draws for the original and the reversed treatment labels.

### Reproduction

We ran R 4.6.1 on Koelsch with one OpenBLAS thread per process.
The two packages came from these commits.

- CMRSS 0.2.24 at `5a42ef2db021dc1d673ff1b55831ba9257aaef3c`
- RIQITE 1.0.2 at `9fb3074c022c9937b2207caf4ced769e716065ee`

With those versions installed, the following commands run the
comparison from a fresh fastperm checkout on Linux. GNU tail combines
the individual runs.

```sh
bash dev/cmrss-benchmark/run.sh
Rscript --vanilla dev/cmrss-benchmark/summarize.R
```

To check the saved results without repeating the timings, the commands
from the fastperm root are

```sh
cd dev/cmrss-benchmark
Rscript --vanilla summarize.R
```

### What changed between runs

The native calculation used the installed CMRSS code with 1,000
draws per batch. For fastperm we gave private copies of the CMRSS
calling functions a replacement for `null_stats_cre()` in the benchmark
process. This left the installed packages unchanged. We passed the
batch size explicitly. At 500 units, 2,000 columns use one million
entries and 20,000 columns use ten million.

The replacement calls RIQITE's whole-number arithmetic directly on
each generated batch. It skips the treatment index matrix and the
extra copy of each batch that CMRSS makes for supplied columns.
Only the two fastperm runs isolate the effect of changing batch size.
We used the same code in all three cases to order the pooled sums,
combine the tests and compute the confidence limits.

Each run starts a fresh R process. We used up to three at once.
Elapsed seconds include data setup, the combined test and confidence
limits. Peak memory is the Linux high-water mark for resident memory
of the R process through the end of the calculation, including package
loading, in MiB (1,048,576 bytes). The worker records an MD5 checksum
of the test, the complete table of limits and the final random-number
state. We compare those checksums for each of seeds 601, 602 and 603.
