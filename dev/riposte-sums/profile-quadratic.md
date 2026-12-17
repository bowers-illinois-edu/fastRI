# Profiling the quadratic calculation

I repeated only the one-pass runs from the [six-score comparison](README.md#six-sums-in-one-pass-and-the-two-sided-minimum-p-test).
I reused its installation, frozen inputs and seeds on each machine.
These commands use the same shell environment as that comparison.
R's `trace()` records six times in `joint_quadratic()` without
editing the source. Each difference measures one of five steps.

- `covariance` includes converting exact scores for each block and
  adding the block covariance matrices.
- `selection` includes solving the equations for the share of each
  score's variance explained by the other retained scores.
- `inverse` covers the final inversion on retained scores.
- `weights` includes finding the common denominator for the weights.
- `evaluation` includes converting each weight to an integer and
  updating the quadratic for every assignment. With six scores the
  code visits six diagonal terms and 15 off-diagonal terms.

I measured the p-values separately in the original worker. They
remain outside these five steps. The `gap` is the time inside the
original quadratic timer before the first and after the last mark.
Time spent recording marks inside the five steps stays in the timings.

## Repeat the measurements

Run from the fastRI checkout with the previous `outcomes.rds` in
`HUBER_WORK`. Use `sha256sum` in place of `shasum -a 256` on Linux.

```sh
out=$(mktemp -d)
cat > "$out/profile.R" <<'EOF'
# At the start of each stage record elapsed time on the same clock
# as joint_combine(). Keep the benchmark and its output unchanged.
worker <- parse(file = "dev/riposte-sums/joint-timing.R")
marks <- numeric()
for (call in worker) {
  eval(call, envir = .GlobalEnv)
  if (identical(call, quote(source("dev/riposte-sums/joint.R")))) {
    at <- c(2L, 3L, 5L, 6L, 11L, 12L)
    commands <- as.list(body(joint_quadratic))[at]
    labels <- vapply(commands, function(x) { as.character(x[[1]]) }, character(1))
    stopifnot(identical(labels, c("<-", "<-", "<-", "<-", "if", "list")),
              identical(lapply(commands[1:4], "[[", 2L),
                        as.list(alist(covariance, kept, inverse, selected))))
    invisible(trace("joint_quadratic", at = at, print = FALSE,
                    tracer = quote(marks <<- c(marks, as.numeric(Sys.time())))))
  }
}
# There are six timestamps for warmup and six for the measured run.
stopifnot(length(marks) == 12L, all(diff(marks) >= 0))
parts <- diff(tail(marks, 6))
names(parts) <- c("covariance", "selection", "inverse", "weights", "evaluation")
gap <- result$q_time - sum(parts)
stopifnot(gap >= 0, gap < 0.01 * result$q_time)
write.csv(cbind(summary, as.data.frame(as.list(parts)), gap,
                retained = length(result$kept)),
          file.path(directory, "profile.csv"), row.names = FALSE)
EOF
(
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
first=yes
for n in 500 5000; do
  for kind in digits15 places2; do
    for B in 1000 10000; do
      for seed in 901 902 903; do
        Rscript --vanilla "$out/profile.R" joint "$n" "$kind" "$B" "$seed" "$out"
        if [ "$first" = yes ]; then
          printf "%s,sha256\n" "$(head -n 1 "$out/profile.csv")"
          first=no
        fi
        hash=$(shasum -a 256 "$out/check.rds" | cut -d " " -f 1)
        printf "%s,%s\n" "$(tail -n 1 "$out/profile.csv")" "$hash"
        echo "$n $kind $B $seed" >&2
      done
    done
  done
done
) > "$out/measurements.csv"
```

## Check the results

I saved the measurements as [quadratic-laptop.csv](quadratic-laptop.csv)
and [quadratic-koelsch.csv](quadratic-koelsch.csv). The hash includes
the six signed sums, retained scores, exact quadratic, component and
combined p-values and final random state. The following R commands
check each run against the original untraced run. The ratio compares
the new quadratic time with the old time for the same seed and inputs.
The two runs took place at different times, so run-to-run variation
also affects that ratio.

```r
read_profile <- function(machine) {
  path <- function(prefix) {
    file.path("dev/riposte-sums", paste0(prefix, "-", machine, ".csv"))
  }
  d <- read.csv(path("quadratic"))
  old <- subset(read.csv(path("joint")), engine == "joint")
  keys <- c("n", "kind", "B", "seed", "engine")
  stopifnot(nrow(d) == 24L, nrow(old) == 24L, !anyDuplicated(d[keys]),
            !anyDuplicated(old[keys]), all(d$retained == 6))
  # The untraced runs include the same binary results and timings for
  # the full quadratic step. Compare exact outputs separately from time.
  x <- merge(d, old[c(keys, "sha256", "quadratic")], by = keys,
             suffixes = c("", "_old"))
  stopifnot(nrow(x) == 24L, all(x$sha256 == x$sha256_old))
  stages <- c("covariance", "selection", "inverse", "weights", "evaluation")
  stopifnot(all(x[stages] > 0), all(x$gap >= 0 & x$gap < 0.01 * x$quadratic),
            all(abs(rowSums(x[stages]) + x$gap - x$quadratic) < 1e-7))
  x$machine <- machine
  x$matrix_steps <- x$selection + x$inverse + x$weights
  x$cov_pct <- 100 * x$covariance / x$total
  x$eval_pct <- 100 * x$evaluation / x$total
  x$ratio <- x$quadratic / x$quadratic_old
  x
}
runs <- rbind(read_profile("laptop"), read_profile("koelsch"))
times <- aggregate(cbind(covariance, selection, inverse, weights, matrix_steps,
                         evaluation, quadratic, total, cov_pct, eval_pct, ratio)
                   ~ machine + n + kind + B, runs, median)
options(width = 190)
print(times[with(times, order(n, B, kind, machine)), ], digits = 4, row.names = FALSE)
print(with(runs, table(B, machine, evaluation > covariance)))
print(aggregate(ratio ~ machine, runs, median))
print(max(runs$gap / runs$quadratic))
```
