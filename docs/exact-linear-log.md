# Proposal for exact one-sided linear tails

For fastRI after 0.1.2. No change to the saddlepoint functions is proposed.

```r
exact_linear_tail(score, treatment, strata = NULL, lower.tail = FALSE,
                  log.p = FALSE, max_states = 100000, max_array_bytes = 2^21)
```

Return one unnamed double. Use the observed treated sum, one fixed
whole-number score per unit and binary treatment. Draw uniformly among
subsets of the observed size independently in each stratum. With NULL
strata, condition on the total treated count. Include all ties in both
P(T >= observed) and, for lower.tail = TRUE, P(T <= observed).
Exact refers to the randomization law. Probabilities use floating point.
Retain the existing score safety checks for now. Defer two-sided tests,
arbitrary thresholds, and changes to score validation.

## Numerical behavior

* Both flags must be single nonmissing logical values. Use natural logs.
  A constant sum or any certain event gives exactly 1 or log probability 0.
  Every observed assignment has positive probability. A completed log
  calculation must be finite and nonpositive. Never return minus infinity
  for an observed tail. Signal an error if the calculation cannot deliver
  a valid result.
* Compute tiny tails without first forming ordinary probabilities.
  Include tied-group transitions, merged states and early acceptance.
  A log of the final ordinary result cannot recover a lost probability.
  Near one, preserve a representable log even if the ordinary probability
  rounds to one. A small strict opposite tail q permits log1p(-q).
  The opposite inclusive tail contains the ties and cannot substitute for q.
  If the true log itself rounds to zero, zero is acceptable.
* On IEEE binary64 with gradual underflow, preserve representable
  subnormals. When the ordinary result rounds to zero, return 0 with
  a warning mentioning log.p. No warning for a positive subnormal.
  Do not promise correctly rounded results for every input. Check the
  two known rounding cases explicitly on platforms supporting subnormals.
* Keep max_states per table and max_array_bytes for the two arrays
  together. Zero array budget forces map storage when a table is needed.
  Neither setting bounds total process memory. Stop on a state limit,
  allocation failure or interruption. Never return a partial p-value
  or silently switch to an approximation.
* Keep diagnostics private. Append log.p after diagnostics in the
  private helper to preserve positional calls. In log mode return
  log.p.value in place of p.value alongside storage and array_bytes.
  Existing ordinary diagnostics stay unchanged. Public export and
  documentation follow review of the numerical implementation.

## Acceptance criteria for the examples

Use independent combinatorial references. Measure absolute error in
log units for small probabilities (at most 1e-9 in the large examples)
and relative error for logs close to zero (at most 1e-10 in the
60-pair example). These are regression thresholds for specific cases.
Repeat with map and array storage and on hosts with different long
double widths before release. Benchmark ordinary and log modes separately.
