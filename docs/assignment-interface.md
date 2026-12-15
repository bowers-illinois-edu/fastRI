# Sharing treatment assignments across packages

In fastRI 0.0.0.9005 callers can use either R or C++ to draw assignments.
Pass `sampler = "cpp"` to either generator to select the
[compiled sampler](cpp-samplers.md). The default is `"R"`.
Callers can request fewer draws on any call.
They can choose integer or double matrices for new draws. Callers
compute the test statistics and p-values. CMRSS can use the same
assignments for several tests. In ri2 a researcher can supply a
difference in medians.

## Calls

```r
# Assign 500 of 1,000 units, with equal probability for each subset.
draw <- complete_randomization_batches(1000, 500, nperm = 10000,
                                       batch_size = 1000, storage = "integer")
first <- draw()       # 1,000 columns
second <- draw(250)   # the next 250 columns

# Fix the treated count in each block at the observed count.
z <- c(1, 1, 0, 0, 0)
block <- c(1, 2, 1, 2, 2)
draw <- blocked_randomization_batches(z, block, nperm = 7, batch_size = 3)
Z <- draw()           # three assignments on five units

# Reuse the three columns in their original order.
replay <- assignment_batches(Z, batch_size = 2)
replay()              # two columns
replay()              # one column
replay()              # NULL
```

## What each caller can rely on

- We sample independently with replacement across assignments.
  Within an assignment we sample independently across blocks.
  In each block we select a uniform subset of the fixed size
  without replacement. Each row represents a randomized unit.
- A caller can request any whole number of columns from zero through
  the batch size. With a positive request, `draw(k)` returns up to k
  columns. Only the last batch can have fewer. A positive request
  after the last draw returns NULL. A zero request always returns a
  matrix with all rows and zero columns. It leaves the position and
  random number state unchanged.
- For new draws, by default we return doubles and as many columns
  as fit in one million entries, with a minimum of one. Use
  `storage = "integer"` for ri2. Replay preserves the supplied
  matrix type, labels and duplicates.
- Given the same sampler, seed and design, changing the batch size
  or storage preserves the ordered assignments and final random
  number state if the caller makes no other random draws.
  Different samplers can produce different assignments at the same seed.
- We never insert an observed assignment. If we draw it by chance,
  we keep it. Replay preserves any observed column the caller supplies.

## Tests before integration

| Caller | What we would check |
| --- | --- |
| RIQITE | Compare ordered whole-number sums, p-values and all lower limits. Keep enumeration in RIQITE. |
| CMRSS | Compare each method's scores on the same columns and the combined p-value. |
| riposte | Reserve the first column for the observation. Check draw(0) when the batch size is one. |
| ri2 | Supply the matching declaration. Map 0 and 1 to the declared labels before imputation. Check every statistic and all three p-value summaries. |

For ri2 I would start with two arms and uniform assignment at fixed
counts. The observed counts alone cannot establish that design.
For other designs callers could still replay supplied matrices.
For whole-number scores, [sample_rank_sums()](public-rank-sums.md)
computes the treated sums in C++ without storing assignments. It
returns one row per draw and one column per score.

## Complete randomization and large blocks in C++

We number the possible subsets in blocks of up to 56 units.
For larger balanced blocks we correct independent fair labels to
obtain the required count. For other large blocks we select a row
uniformly from the remaining rows at each step. Neither method
requires counting all possible subsets in those
blocks. For complete randomization we use one block. The practical
limits are memory and R's matrix dimensions.

In dev/outcome-tests/test-large-blocks.R we compare both assignments
and treated sums with independent sample.int() selections. We include
two interleaved blocks of 100,000 units each. We also check which
draws tie the observed sum with decimal outcomes. The public R
interface tests are in tests/testthat/test-batch-interface.R.

See docs/benchmark-machines.md for timings and reproduction commands.

## Two fixes in the R generators

With 25,000 pairs and 100,000 requested draws, R previously tried to
store 25,000 x 100,000 = 2,500,000,000 as an integer. R's largest
integer is 2,147,483,647. We now compute the product as a double.
I verified that a caller can request just one column and get the same
assignment as 25,000 independent choices between the two members of
each pair.

When everyone or no one receives treatment, both generators now
return the fixed assignment without using random numbers. Previously
R shuffled the rows when everyone received treatment in a single
block. Callers who used that design will see different random draws
later in the same R session unless they reset the seed.

Both tests in tests/testthat/test-batch-interface.R passed. For the
three ri2 benchmark designs I compared 1,000 draws before and after
the fixes using seeds 701 through 703 and both storage types.
Every assignment and final random number state matched.

After both fixes, `devtools::check()` on fastRI 0.0.0.9002 reported
zero errors, warnings or notes.
