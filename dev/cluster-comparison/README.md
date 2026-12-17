# Drawing assignments for 100 schools

We randomized 100 schools. Under complete randomization we treated
30 schools. In the blocked trial we treated 2, 4, 6, 8 and 10
schools in five districts of 20 each.
The schools had 6 to 14 pupils apiece. We returned an integer
matrix with one row per pupil in the original order and one
column per assignment. We timed the draws for all 1,000 pupils.
We did not compute a test statistic.

## Seconds for 10,000 assignments

We report the median of three elapsed times. We used R 4.6.2,
fastRI 0.0.0.9007 and randomizr 2.0.1. We rotated the order so
we timed each method first once.

| Computer | Design | randomizr clusters | randomizr on schools | fastRI |
|---|---|---:|---:|---:|
| Laptop | Complete | 1.524 | 0.318 | 0.009 |
| Laptop | Blocked | 3.442 | 0.369 | 0.009 |
| Koelsch | Complete | 7.482 | 1.464 | 0.031 |
| Koelsch | Blocked | 23.630 | 2.107 | 0.031 |

We saved all repetitions for 1,000 and 10,000 assignments on the
[laptop](laptop.csv) and [Koelsch](koelsch.csv). We also kept the
[first Koelsch run](koelsch-1.0.1.csv) with randomizr 1.0.1.
Other researchers were running jobs on Koelsch. We compare methods
within each computer. At 1,000 draws we measured just one
millisecond for fastRI on the laptop, so we report the longer
runs here.

## What we learned from randomizr

In [randomizr's blocked cluster design](https://declaredesign.org/r/randomizr/reference/block_and_cluster_ra.html)
we can specify the number of treated schools in each district with
`block_m`. In fastRI we infer these counts from the observed labels.
We would need a different generator to reproduce a trial in which
the number of treated schools could change between assignments.

We inspected `cluster_ra()`, `block_and_cluster_ra()` and
`obtain_permutation_matrix()` in randomizr 2.0.1. For these designs
randomizr calls `conduct_ra()` for each draw. It groups pupils by
school and restores their row order each time. It uses base R
for both operations. We found no calls to tidyverse packages there.

We timed a second use of randomizr to see how much we could save
by grouping pupils once. We passed one row per school to
`declare_ra()` and copied the results to pupils in one operation.
For the blocked trial on the laptop we saved 3.442 - 0.369 = 3.073
seconds. We also changed which randomizr functions we called, so
we cannot attribute the entire saving to grouping pupils once.

With fastRI we recorded the school of each pupil once. We used
`cluster_randomization_batches()` with `sampler = "cpp_grouped"`
and requested every column in one batch. For the 100 schools
without blocks we grouped choices. For 20 schools per district
we drew a subset by number. We included all setup, conversion to
integers and copying assignments to pupils in the timings.

## Reproduction

With both packages and testthat installed, we ran these commands
from the repository root. The timing script requires a new output
file.

```sh
cd dev/cluster-comparison
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla test-designs.R
Rscript --vanilla timing.R new.csv
```

We checked the number of treated schools and the labels of all
pupils after each timed run. In separate tests we checked the
treatment frequencies of schools. We also checked how often two
schools in different districts both received treatment. For one
school in district four and one in district five we expect
(8/20) * (10/20) = 0.20. If we reused the same random order in
both districts, schools in the same position would both receive
treatment with probability 8/20 = 0.40.
