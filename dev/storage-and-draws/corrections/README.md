# Switching the row sampler for corrections

See [the results](../../../docs/correction-timing.md). We compare
the public cpp_rule algorithm (baseline), the earlier private 15-bit
prototype (candidate) and a new private version (switch). The switch
changes only the step where we correct the initial number of marks.

We allocate one integer per stratum per batch. We store -1 when we
keep R's method. Otherwise we store the rejection threshold for
[Lemire's Algorithm 5](https://arxiv.org/abs/1805.10941v5). This saves
a division during repeated proposals from the same set of rows.
The earlier prototype sometimes divides during a proposal. The
comparison with that prototype therefore includes both changes.

## Reproduce the experiment

On each computer follow the [earlier build instructions](../integers/README.md)
through the line that checks for finished tests. We used the same
source.tar on the laptop and Koelsch. We used R 4.6.2 on both machines.
In the same Bash or zsh session, run

```sh
set -eu
mkdir corrections
cd corrections
cp "$dev"/corrections/{policy.h,policy.cpp,corrections.patch,test-corrections.R,test-times.R,build.sh,time.sh,time.R,report.R} .
sh build.sh >build.log 2>&1
grep '^finished tests' build.log
sh time.sh >timing.log 2>&1
grep '^finished timings' timing.log
```

We use the two earlier temporary libraries plus a third temporary
installation of the modified package. Keep all three separate from
regular R libraries. We test the compiled choice for every size up to
32,768. We use an independent R reconstruction of the seeded assignments
for both starts, direct selection and mixed strata.

In time.R we call the [same upper-tail test](../strata/study.R) for
one treated sum with ties. We include score preparation and the
p-value calculation. We exclude compilation, warmup, garbage collection
before each call and verification. We use 10,000 assignments per test.
We choose the nearest whole number treated to 40% and 45% at ten
sizes. We also include 512 treated of 2,049 and the earlier study's
interleaved interior design. We use the same randomized order of
designs across builds for a given seed. In time.sh each build goes
first, second and third once across seeds 901, 902 and 903.

## Compare machines

Save each times.csv as laptop.csv or koelsch.csv in the same
directory as report.R. Run the following command there or in this
directory to reproduce summary.csv from the archived data.

```sh
Rscript --vanilla report.R
```

We compare hashes of ordered sums and random states across machines.
Within each computer test-times.R checks seeded agreement with the
intended reference for every single-stratum design. We compare the
tail counts and check printed p-values against the exact fractions.

In summary.csv, current, previous and switched are the median elapsed
seconds for baseline, candidate and switch. The suffix _cpu denotes
processor seconds. The last two columns count seeds for which the
switch took less elapsed or processor time than the current package.

