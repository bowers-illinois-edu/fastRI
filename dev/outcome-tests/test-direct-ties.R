# In each pair the two outcomes are identical. Whichever member we
# treat, we get exactly the same three values. Every draw must tie.
source("dev/outcome-tests/direct.R")
source("dev/outcome-tests/run-test.R")
z <- rep(c(1, 0), each = 3)
block <- rep(3:1, 2)
y <- rep(c(0.1, 0.2, 0.3), 2)
B <- 1000L
set.seed(901)
tied <- run_test("direct", z, block, y, B)

# A blanket tolerance for ties could hide a real difference. Make one
# unit's outcome slightly smaller. Exactly the draws treating its
# partner should still tie the observed sum.
y[6] <- y[6] - 2^-40
set.seed(901)
Z <- subset_batches(z, block, B)()
expected <- Z[3, ] == 1
stopifnot(any(expected), any(!expected))
set.seed(901)
near <- run_test("direct", z, block, y, B)
print(c(all_tied = tied$p, expected_tied = 1, near = near$p,
        expected_near = (1 + sum(expected))/(1 + B)))
stopifnot(all(tied$tail), tied$p == 1, identical(near$tail, expected))
