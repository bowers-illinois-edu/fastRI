# Private C++ comparison for unequal groups

We applied [one patch](unequal.patch) to a temporary copy of
fastRI 0.0.0.9005. We extended [the method for equal groups](../../../../docs/complete-sampler.md)
to stop at the requested treated count. We used the same rule
to allocate memory and to choose the sampling method. We kept
the existing code for fixed strata and pairs. To test the same
routine at five and 10,000 units, we used it in every other
stratum in the private `cpp_smaller` sampler.

In the CSV files, `prototype` denotes that private build.
We used the public build for `cpp_smaller` and loaded it alongside
libcoin for `libcoin`. We checked the library path in each R process.
The [results](../../../../docs/unequal-sampler.md) concern the full
upper-tail test of one sum.

## Reproduction

We used the same [software, scores and timing rules](../README.md)
as before. The [preparation script](prepare.sh) uses the same
[driver](../../fractions/fractions.py) and [worker](../../timing/worker.R)
with the private sampler in the position formerly occupied by `cpp`.
For each machine, allocation and draw count, we used each of the
six orders of the methods once. We gave each method the same six
seeds. We included libcoin's moment calculations and extraction
of the simulated sums. For all three methods we included ties
and added the observation once.

We used the same source archive on both machines. Its SHA-256 was
`e8a69885599b55cee354c98853d96a0746c701b702e442f602a7caf905968e8c`.
We can rebuild the archive with `R CMD build .` from the fastRI
root. We check the [source files](../../public/source.sha256)
because the timestamps in a new archive can differ.

With the archive in the root we can repeat the experiment as follows.

```sh
set -eu
work=$(mktemp -d)
d=dev/smaller-group/near-balance/prototype
sh "$d/prepare.sh" "$work"
cp "$d/replay.R" "$work/"
cd "$work"
sh build.sh > build.log 2>&1
tail -10 build.log
sh time.sh > time.log 2>&1
tail -4 time.log
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
R_LIBS="$work/smaller/lib" Rscript --vanilla replay.R
echo "$work"
```

## Verification

On each machine the private build met all
$27 + 160 + 3 + 18 + 18 = 226$ expectations in the
[reviewed tests](../test-unequal.R). After timing we verified
the tails against the stored sums. The complement check in
`verify.R` concerns only the public sampler. With the prototype
we [replayed](replay.R) each run in batches of 100 columns.
We verified the treated count, every sum and the final random
state. We excluded these checks from the timings.

We saved the two copies of `times.csv` as [laptop.csv](laptop.csv)
and [koelsch.csv](koelsch.csv). In this directory
`Rscript --vanilla summarize.R` compares both files with the
[earlier runs](../README.md). For each method, seed, allocation
and draw count the ordered sums and final random state matched
across machines. In [summary.csv](summary.csv) we give median,
minimum and maximum elapsed seconds plus median and maximum
peak resident memory of the whole R process in MiB.
