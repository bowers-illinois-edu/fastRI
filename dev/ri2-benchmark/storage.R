# Isolate the cost of looking up potential outcomes in the local ri2
# checkout. Compare the same binary values with two R storage types.
library(ri2)
source("R/assignment-batches.R")
source("R/complete-randomization.R")
n <- 1000L
B <- 1000L
z <- rep(c(0, 1), n/2)
data <- data.frame(Z = z, Y = sqrt(seq_len(n)))
pos <- ri2:::generate_pos(data$Y, z, 0)
declaration <- randomizr::declare_ra(N = n, m = n/2)
difference <- function(d) {
  median(d$Y[d$Z == 1]) - median(d$Y[d$Z == 0])
}
measure <- function(Z, stage) {
  if (stage == "lookup") {
    return(apply(Z, 2, function(a) { match(a, colnames(pos)) }))
  }
  if (stage == "impute") {
    return(apply(Z, 2, function(a) { ri2:::switching_equation(pos, a) }))
  }
  # Under a zero sharp effect the two full tests use identical outcomes.
  outcome <- if (stage == "with_imputation") { "Y" } else { NULL }
  fit <- conduct_ri(test_function = difference, outcome = outcome, data = data,
                    declaration = declaration, permutation_matrix = Z, sims = B)
  list(fit$sims_df, summary(fit))
}
cat("seed,stage,storage,seconds\n")
for (seed in 701:703) {
  set.seed(seed)
  Z <- complete_randomization_batches(n, n/2, B, B)()
  inputs <- list(double = Z, integer = matrix(as.integer(Z), n))
  if (seed == 702) { inputs <- rev(inputs) }
  for (stage in c("lookup", "impute", "with_imputation", "without_imputation")) {
    answers <- list()
    for (type in names(inputs)) {
      elapsed <- system.time({ answers[[type]] <- measure(inputs[[type]], stage) })
      cat(seed, stage, type, elapsed[["elapsed"]], sep = ",")
      cat("\n")
    }
    stopifnot(identical(answers$double, answers$integer))
    if (stage == "with_imputation") { reference <- answers$double }
    if (stage == "without_imputation") { stopifnot(identical(answers$double, reference)) }
  }
}
