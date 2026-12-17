# The reviewed tests now run with the package tests. To repeat them
# from dev/exact-coin with the installed prototype, use this file.
library(testthat)
.exact_linear_tail <- getFromNamespace(".exact_linear_tail", "fastRI")
test_file("../../tests/testthat/test-exact-array.R", stop_on_failure = TRUE)
