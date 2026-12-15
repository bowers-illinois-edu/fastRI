# Drawing half the units under complete randomization

These timings concern the prototypes. For the public functions in
fastRI 0.0.0.9004 use [`sampler = "cpp"`](cpp-samplers.md).

For complete randomization of 50,000 treated units out of 100,000,
I would use the new C++ option, `sampler = "fair_bits"`. In blocks
of 50 I would use the default. Both options are prototypes in
`dev/outcome-tests/`. They give different draws for the same seed.

## Full tests of the treated sum

I timed generation through the upper-tail p-value for one continuous
outcome. In both C++ versions I added the treated outcomes during
sampling. I timed libcoin's scalar greater test on its own draws with
its own p-value convention. The entries are median seconds over seeds
901, 902 and 903. I varied method order and excluded compilation.
Both designs have 100,000 units and half treated in each block.

| Machine | Design | Draws | Default C++ | New C++ | libcoin |
| --- | --- | ---: | ---: | ---: | ---: |
| Laptop | Complete | 1,000 | 1.289 | 0.127 | 0.427 |
| Laptop | Complete | 10,000 | 12.851 | 1.236 | 4.209 |
| Laptop | Blocks of 50 | 1,000 | 0.172 | 0.421 | 0.566 |
| Laptop | Blocks of 50 | 10,000 | 1.674 | 4.117 | 5.585 |
| Koelsch | Complete | 1,000 | 2.923 | 0.245 | 1.295 |
| Koelsch | Complete | 10,000 | 29.003 | 2.356 | 12.831 |
| Koelsch | Blocks of 50 | 1,000 | 0.489 | 0.735 | 1.056 |
| Koelsch | Blocks of 50 | 10,000 | 4.735 | 7.236 | 10.140 |

When a caller needs the assignments themselves, we can return
matrices in batches. For 10,000 draws under complete randomization,
generating matrices alone took 1.050 seconds on the laptop and 4.507
on Koelsch with the new sampler. Including scoring by `crossprod()`
and computing the p-value took 2.263 and 7.067 seconds respectively.

## How we draw an assignment

By default we select 50,000 rows one at a time. With the new option
we start with an independent fair coin toss for each unit. R can give
us 30 tosses at once by drawing a uniform integer from zero through
`2^30 - 1`. Each possible sequence of 30 zeros and ones corresponds
to exactly one such integer. We need `ceiling(100000 / 30)`
or 3,334 draws to start.

Suppose we get 50,120 treated units. We draw a row uniformly from
all 100,000 rows. If it belongs to the treated group, we switch it
to control. Otherwise we try again. We stop after 120 switches.
If we start with too few treated units, we switch controls to treatment.

Each eligible unit has the same chance to switch. Relabeling the
units changes neither the probabilities of the initial assignments
nor the rule for switching. We can turn any set of 50,000 units
into any other such set by relabeling. So all final sets have the
same probability.

In a block of 50, the default sampler selects all 25 treated units
using one random integer. The new method needs two integers before
we even start correcting the count. We keep the default method
for unequal allocations regardless of the option.

I used `std::bitset<30>::count()` to count treated units in each
group. In a separate comparison of compiler output at `-O2`, both
this method and the C++20 function `std::popcount()` compiled to
the same instructions on each machine. Apple clang used hardware
instructions. GCC with Koelsch's R settings called a counting
routine. We added no library dependency.

## What the tests cover

For two treated units out of four, we can check the correction by
listing every possible order in which to visit the four rows. We can
ignore repeated visits because after the first visit the unit cannot
switch again. We stop when two units are treated.

I checked all 16 preliminary assignments and all 24 orders in R.
Each pair occurred in 16 x 24 / 6 = 64 cases. I compared 4,096
seeded C++ draws with the R reference. These draws covered every
initial assignment and every possible order of switches. I also
checked 100,000 units, interleaved blocks, ties and changes in
batch size. See `dev/outcome-tests/test-fair-bits.R`.

For each sampler the direct and matrix calculations agreed on every
upper-tail decision in these benchmarks. Across machines all 60
recorded p-values matched for the same method, design, draw count
and seed. See `dev/outcome-tests/README.md` for reproduction commands
and [the permutation memo](permutations.md) for the limitations
with decimal ties.
