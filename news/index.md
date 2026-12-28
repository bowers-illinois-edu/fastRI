# Changelog

## fastRI 0.2.3

- With
  [`perm_test()`](https://bowers-illinois-edu.github.io/fastRI/reference/perm_test.md)
  we can now compute an exact or Monte Carlo p-value for a statistic we
  supply. We pass the outcome data and the observed treatment vector
  separately. For each assignment fastRI calls our function with the
  outcome data and one treatment vector. We can use a vector, a matrix
  or a data frame for the outcome data.
- Both methods support complete and blocked randomization of individuals
  or whole clusters. For a two-sided test we specify the reference value
  in `center` independently of the observed assignment.
- With `method = "exact"`, fastRI includes the observed assignment once
  among all possible assignments. With `method = "monte_carlo"`, fastRI
  includes the observation once in addition to all `nperm` draws, even
  when we draw the observed assignment again.
- If everyone in a block received the same treatment,
  [`perm_test()`](https://bowers-illinois-edu.github.io/fastRI/reference/perm_test.md)
  stops and identifies the block so we can check the design and the
  input rows. The assignment generators still retain those blocks.

## fastRI 0.2.2

- If you used a factor with an explicit `NA` level in `strata`, for
  example one created with
  [`addNA()`](https://rdrr.io/r/base/factor.html), we recommend
  rerunning the analysis with 0.2.2. Earlier versions could omit that
  block, draw assignments that violated the block restrictions or return
  incorrect p-values. fastRI now keeps the block. A missing factor code
  still causes an error.
- For example, we flip a fair coin independently in each of three pairs
  to choose one person for treatment. Each pair has scores 0 and 1. We
  observe a treated sum of 2. The eight possible sums are 0, 1, 1, 1, 2,
  2, 2 and 3, so the upper-tail p-value is 4/8. When we used an explicit
  `NA` level for the third pair and treated the person who scored 0 in
  that pair,
  [`exact_linear_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_linear_tail.md)
  in 0.2.1 omitted that pair and returned 1/4.
- With
  [`exact_assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_assignment_batches.md)
  we can now evaluate our own statistic on every assignment under
  complete or blocked randomization of individuals or whole clusters.
  Each column gives one assignment. The observed assignment occurs
  exactly once. We must name all arguments after `treatment`.
- In the new vignette “Choosing a batch size for exact randomization
  tests” we show how to limit matrix size and combine results when the
  last batch is short.

## fastRI 0.2.1

- If you used complex numbers as block labels in `strata`, we recommend
  repeating your analysis with 0.2.1. In 0.2.0, fastRI could pool two
  blocks when R converted their distinct labels to the same text. fastRI
  now compares both the real and imaginary parts of each label.
- When fastRI pooled blocks, it could draw the wrong number of treated
  individuals or clusters within a block. It could also return incorrect
  p-values. For example, suppose we treat one person in each of two
  pairs. Both people in the first pair score 1. Both in the second
  score 0. The treated sum is 1 for all four possible assignments, so
  each one-sided p-value is 1. When fastRI pooled the pairs, it also
  counted two assignments with both treated people in the same pair. The
  two extra sums were 0 and 2, so
  [`exact_linear_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_linear_tail.md)
  returned 5/6 for each tail.

## fastRI 0.2.0

- [`exact_linear_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_linear_tail.md)
  computes a one-sided p-value for the treated sum of fixed whole-number
  scores under complete or blocked randomization. It keeps the observed
  treated count in every block. Both tails include ties. The default is
  the upper tail. Use `lower.tail = TRUE` for the lower tail.
- Use `log.p = TRUE` to compute natural log probabilities directly. For
  extremely small tails, rounding can differ across platforms. If the
  ordinary probability rounds to zero, the function warns and returns
  zero.
- `max_states` limits the number of unresolved states in each table.
  Exceeding it stops the calculation. `max_array_bytes` controls storage
  for the two arrays. Sparse maps use separate memory.
- The new function draws no random numbers. Existing saddlepoint
  functions, samplers and their defaults are unchanged.

## fastRI 0.1.2

If you used
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
or
[`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md)
in an earlier version, consider repeating the calculation, especially
when score differences vary widely across strata, scores are tied, or a
large contribution is fixed across assignments.

- The saddlepoint search could stop too early and change a test
  decision. Consider 12 pairs with one treated person per pair. Eight
  pairs have scores -1 and 1, and four have scores -1e-8 and 1e-8. The
  higher scorer receives treatment in all eight large pairs and three
  small pairs. The approximate upper-tail p-value changed from 0.07275
  in 0.1.1 to 0.000953 in 0.1.2. Exactly five of the 4,096 assignments
  reach or exceed the observed sum, giving an exact p-value of 0.001221.
- When rounding prevents a reliable search, fastRI now reports a
  precision error. In a two-sided test this can happen in either tail.
- We corrected rounding errors in the variance for tied scores and in
  the observed sum when a large contribution is fixed.
- Computing the cumulant generating function and its first two
  derivatives together in C++ made one-sided linear tests about 9 to 20
  times faster across five benchmark designs on two machines. The exact
  cases, samplers and their defaults are unchanged.

## fastRI 0.1.1

- For linear statistics we now preserve small differences between scores
  with a large common offset within a stratum. Rounding the stratum
  means could change the permutation mean, standard deviation and
  saddlepoint p-value. We also compute the standard deviation before
  restoring the original score units so that an intermediate sum of
  squares need not fit in R’s numeric range.

- When treatment varies in just one stratum with one treated unit or one
  control,
  [`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
  now computes exact p-values for all three alternatives, including
  ties. For a supplied interior threshold,
  [`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md)
  still computes an approximation.

- Near the permutation mean,
  [`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md)
  and
  [`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
  now evaluate the linear saddlepoint approximation more accurately. In
  some cases fastRI 0.1.0 returned `NaN` or a value outside \[0, 1\].

- Both functions now report an error if the Lugannani-Rice formula gives
  an invalid probability, including for the opposite tail of a two-sided
  test. With few distinct sums, the approximation can still differ
  substantially from the exact p-value.

- We left the samplers and their defaults unchanged.

## fastRI 0.1.0

This is the first versioned release under the fastRI name. The functions
originally named `fastperm_*` retain their names.

### Random assignments

- Researchers can draw binary assignments in batches under complete or
  blocked randomization of individuals or whole clusters. They can
  replay supplied assignments in order, including repeats.
- [`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
  computes several treated sums on the same assignments in C++.
  [`exact_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_rank_sums.md)
  enumerates the joint distribution under complete randomization. Both
  take whole-number scores supplied by the caller.
- The assignment generators still default to `"R"`. The default for
  [`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
  is `"cpp"`. Changing samplers can change seeded draws. The README
  describes how to reproduce a sequence.

### Changes to p-values since 0.0.0.9007

- Two-sided linear tests retain the observed sum and include an equally
  distant opposite extreme. For five pairs scored 0.1 and 0.2 with the
  lower score treated in every pair, the p-value changed from 0.03125 to
  2/32 = 0.0625.
- For interior linear tails we compute the weighted mean and variance
  directly. We removed the numerical difference step that could produce
  undefined p-values after a change of units.
- For quadratic tests we account for score units when checking for
  redundant columns. The Gaussian approximation remains the default. The
  saddlepoint option remains available for low dimensions.

The vignette *Choosing an approximation for a permutation p-value*
compares both approximations with exact p-values, including cases where
the choice changes a decision at 0.05.
