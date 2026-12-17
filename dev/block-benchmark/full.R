# Change only the simulation step in a private copy of the RItools test.
# Keep the observed statistic, covariance calculations and tie rule in RItools.
source("R/assignment-batches.R")
source("R/complete-randomization.R")
source("R/blocked-randomization.R")

batched_sigma_x_test <- function(ri, batch_size = NULL) {
  function(X, strata, z, ...) {
    simulate_T_under_null <- function(X, strata, n1_per_stratum, sigma_x,
                                      n_simulate) {
      sizes <- tabulate(as.integer(strata))
      pi_i <- (n1_per_stratum / sizes)[as.integer(strata)]
      rot <- ri$XtX_pseudoinv_sqrt(sigma_x, mat.is.XtX = TRUE)
      Y <- as.matrix(X %*% rot)
      if (is.null(batch_size)) {
        draw <- blocked_randomization_batches(z, strata, n_simulate)
      } else {
        draw <- blocked_randomization_batches(z, strata, n_simulate, batch_size)
      }

      # Keep one statistic per assignment for RItools's return value.
      # Each row of the cross-product corresponds to one assignment.
      out <- numeric(n_simulate)
      offset <- 0
      while (offset < n_simulate) {
        Z <- draw()
        d <- crossprod(Z - pi_i, Y)
        out[offset + seq_len(ncol(Z))] <- rowSums(d^2)
        offset <- offset + ncol(Z)
      }
      out
    }
    test <- ri$sigma_x_test
    scope <- new.env(parent = ri)
    scope$simulate_T_under_null <- simulate_T_under_null
    environment(test) <- scope
    test(X, strata, z, ...)
  }
}
