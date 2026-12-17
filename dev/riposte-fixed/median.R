# An isolated alternative for riposte c6199d6. Only the three local
# functions on the call path to the median need a new environment.
with_exact_median <- function(reference) {
  env <- new.env(parent = reference)
  # The caller also needs the original functions with no local changes.
  for (name in c("riposte_exact_outcomes", "riposte_minp")) {
    env[[name]] <- reference[[name]]
  }
  for (name in c("riposte_exact_scores", "riposte_exact_block_scores",
                 "riposte_exact_huber", "riposte_exact_median")) {
    fun <- reference[[name]]
    environment(fun) <- env
    env[[name]] <- fun
  }

  # For position j we need fewer than j smaller entries and at least
  # j entries no larger. Check both middle entries in an even block.
  # This also handles repeated values that really are equal.
  body(env$riposte_exact_median) <- quote({
    n <- length(v)
    positions <- unique(c((n + 1L) %/% 2L, n %/% 2L + 1L))
    proposed <- riposte_exact_order(v)[positions]
    for (i in seq_along(positions)) {
      x <- v[proposed[i]]
      j <- positions[i]
      if (sum(v < x) >= j || sum(v <= x) < j) {
        # Convert to a common positive denominator only if the
        # provisional order displaced a middle value. riposte already
        # orders arbitrarily large integer numerators for exact tails.
        den <- riposte_exact_lcm(gmp::denominator(v))
        counts <- riposte_exact_counts(gmp::numerator(v * den))
        proposed <- order(-counts$more)[positions]
        break
      }
    }
    sum(v[proposed]) / length(positions)
  })
  env
}
