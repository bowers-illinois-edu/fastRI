# Sampling pairs in a study with several kinds of strata

I added `sampler = "cpp_pairs"` to `blocked_randomization_batches()`
and `sample_rank_sums()`. All 642 test expectations passed on both
machines, including checks of the original defaults.

I kept the defaults because changing samplers can change a p-value
for a given seed. For 100,000 units in pairs and seed 901, I got
0.0441 with `"cpp"` and 0.0432 with `"cpp_pairs"` at 10,000 draws.

## Time for an upper-tail test

I timed an upper-tail test of the treated sum from setup through
the p-value. I report seconds for 10,000 draws with 100,000 units at seed 901.
In the mixed study I put half the units in pairs. In the remaining
strata I varied the treated fraction from 10 of 100 to 90 of 100.
I used the same mix of larger strata in the study without pairs.

| Machine | Units in pairs | Original C++ | Prototype | libcoin |
| --- | --- | ---: | ---: | ---: |
| Laptop | All | 5.425 | 0.849 | 4.945 |
| Laptop | Half | 6.987 | 4.572 | 5.239 |
| Laptop | None | 8.441 | 8.480 | 5.163 |
| Koelsch | All | 23.396 | 2.154 | 11.200 |
| Koelsch | Half | 20.082 | 9.380 | 10.477 |
| Koelsch | None | 16.557 | 16.433 | 10.069 |

With 10,000 units I ran three seeds. On both machines the prototype
had the lowest median time for paired and mixed studies at both
1,000 and 10,000 draws. Without pairs libcoin was fastest.

For the large mixed study the R process peaked at 96 MiB on the
laptop and 87 MiB on Koelsch with the prototype. With the original
C++ sampler the corresponding peaks were 99 and 88 MiB.

## Which assignments we draw

We divide pairs with one treated member into groups of up to 30.
For each assignment we draw a fresh uniform integer from 0 through
`2^30 - 1` for each group. We use one bit to select the treated
member of each pair.
Every pattern of 30 choices occurs once among those integers.
We discard unused bits before the next assignment. We use the
existing sampler for all other strata.

In a small test we give one unit per stratum a score of one and
all others zero. We observed a treated sum of three.
With two pairs and two triples we treat one in each pair,
one in the first triple and two in the second. Among the
2 x 2 x 3 x 3 = 36 possible assignments, nine tie the observed
sum and two exceed it. The exact upper tail is 11/36.
I reproduced all 10,000 sampled assignments in R. I checked
the sums of two scores on each assignment. Without pairs,
both fastRI samplers returned identical sums and left R's
random number generator in the same state.

I included ties and added the observed assignment once to the
sample when calculating each Monte Carlo p-value. I saved libcoin's result
without the extra observation separately. The scripts and results
for 1,000 and 10,000 draws are in `dev/pair-benchmark/`.

## Package tests

Existing calls still use R for blocked assignments and C++ for
sums. With the same C++ sampler and seed in both functions, callers
can reproduce the sums for the assignments they drew.

In `tests/testthat/test-cpp-pairs.R` I reconstructed both defaults
independently in R. In a triple with two treated units, the R
sampler draws two unit indices. The C++ sampler draws one of
the three possible subsets. We can detect a change in either
method even if both still produce the correct null distribution.

For the new option I use a score of `2^(i - 1)` for unit `i`.
Each of the 36 assignments has a distinct sum of these scores.
I move this score through each column to check that we use the same
assignment for all three scores. I also draw 10 of 100 and 90 of
100 separately in R to check independence across the two strata.

On the laptop I reran all three designs with the installed package
at seed 901 for 100,000 units and 10,000 draws. For each design
I reproduced the prototype's ordered sums and final random state.

I also fixed a problem in my first implementation. After saving
and restoring a batch generator in R, I could no longer draw
assignments. I now look up the C++ routine when drawing each batch.
In `tests/testthat/test-batch-interface.R` I verified that a restored
generator reproduces the remaining draws with either C++ sampler.

## Package checks

I ran `devtools::check()` on the same fastRI 0.0.0.9005 source
on both machines. R could not verify the C++ registrations when I
passed the routine through a local variable. I now call the two
registered routines by name. R verified both calls on both machines.

The laptop check finished with no errors, warnings or notes.
On Koelsch I got one note about `-march=nocona` in the conda R
compiler settings. I omitted that flag for one run using a temporary
Makevars file. The check then finished with no errors, warnings
or notes. I left the permanent compiler settings unchanged.

I committed the sampler, tests, README and help pages locally in
4575757. All 12 files match the source checked on both machines.
We still need to coordinate the rename with riposte before pushing.
