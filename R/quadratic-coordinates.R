.quadratic_coordinates <- function(M, Vd) {
  # Change coordinates in the metric and the scores together. Small
  # diagonal entries alone need not indicate redundant scores. Divide
  # the rotation back by the same scales to preserve the chosen weights.
  scale <- sqrt(diag(M))
  scale[scale == 0] <- 1
  normalized <- M / outer(scale, scale)
  rot <- sweep(.quad_inv_sqrt(normalized), 1, scale, "/")
  if (identical(M, Vd)) {
    # The retained coordinates have unit covariance. Avoid an arbitrary
    # second rotation of the quadrature grid for repeated eigenvalues.
    rotr <- rot
    lambda <- rep(1, ncol(rot))
  } else {
    # In a different metric we need the weights of the transformed
    # covariance and only its nonzero directions for quadrature.
    Sigma_y <- crossprod(rot, Vd %*% rot)
    eig <- eigen((Sigma_y + t(Sigma_y)) / 2, symmetric = TRUE)
    keep <- eig$values > sqrt(.Machine$double.eps) * max(eig$values)
    lambda <- eig$values[keep]
    rotr <- rot %*% eig$vectors[, keep, drop = FALSE]
  }
  list(rotation = rotr, weights = lambda)
}
