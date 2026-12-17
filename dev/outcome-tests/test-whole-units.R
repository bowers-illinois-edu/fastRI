# Check recorded outcomes before drawing assignments.
source("dev/outcome-tests/whole-units.R")

check_whole_units <- function(convert) {
  for (units in list(1:8, c(1, 2, 3, 3, 2, 1))) {
    stopifnot(all(convert(units / 10, digits = 1) == units))
  }
  # Multiplication by 100 need not recover a whole number exactly.
  # We must still recognize a measurement recorded as 0.29.
  cents <- c(-29, 0, 101)
  stopifnot(all(convert(cents / 100, digits = 2) == cents))
  # Reject a real difference that the requested precision would erase.
  off_grid <- (1:8) / 10
  off_grid[3] <- off_grid[3] - 2^-40
  stopifnot(inherits(try(convert(off_grid, digits = 1), silent = TRUE), "try-error"))
  # We cannot guarantee exact addition for all subsets at this scale.
  large <- c(2^52, 2^52, 1)
  stopifnot(inherits(try(convert(large, digits = 0), silent = TRUE), "try-error"))
}

check_whole_units(whole_units)
