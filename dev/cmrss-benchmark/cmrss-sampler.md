# Reproducing the comparison with CMRSS's own draws

We used the [same R and package versions](three-way.md) as before.
From the fastRI root we ran the following commands with the path to
`R/CMRSS_CRE.R` from CMRSS 0.2.25 at commit `d9299ff`. We used
`koelsch` in place of `laptop` on Linux.

```sh
export CMRSS_CRE_SOURCE=/absolute/path/to/CMRSS/R/CMRSS_CRE.R
python3 dev/cmrss-benchmark/run-whole-tail.py laptop --cmrss
```

We also passed `--saved "$work"` on each machine. This optional
argument points to the [earlier run](three-way.md) with files
`601-native.rds`, `602-native.rds` and `603-native.rds`. We required
the new results from unmodified CMRSS to match those files byte for byte.

We compiled both C++ functions in a temporary directory and ran
seven test files before timing. The script prints the directory
where it saves the RDS files and the CSV with the measurements.
Each R process loads the same libraries and prepares the same private
copies before timing. For `current-cmrss` we call the installed
`CMRSS::cmrss()` unchanged. For `revised-cmrss` we use those copies
with the five changes and call the installed `CMRSS:::null_stats_cre()`.
We ran the revised version first for seed 602 and second for 601 and 603.

We timed the combined test and the search for all 500 lower limits
with `system.time()`. We measured peak resident memory for each
process with `wait4()`, including startup and saving results.
For the revised version we recorded the total time for all four
calls to `null_stats_cre()` in `null_seconds`. We left the original
CMRSS calls untouched.

CMRSS reports only the combined p-value. We saved the two one-sided
p-values as well for the revised version, so the two RDS files have
different checksums. After each pair of runs we [replayed both tests](verify-cmrss-sampler.R)
with the installed CMRSS functions outside the timed processes.
We required exact agreement on both one-sided p-values, the combined
test, all limits and the final state of R's random number generator.

The [results](../../docs/cmrss-sampler.md) use the medians of the
three measurements for each version on the [laptop](cmrss-sampler-laptop.csv)
and [Koelsch](cmrss-sampler-koelsch.csv).
