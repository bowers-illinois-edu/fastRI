# The timing comparison is meaningful only if each method returns exactly
# the same columns and leaves the next random draw unchanged.
source("dev/block-benchmark/storage.R")
block <- rep(1:4, 50)
z <- rep(c(1, 0), each = 100)
set.seed(201)
expected <- existing_generator("RItools", block, z, 5, 5)(5)
state <- .Random.seed
for (method in methods_to_time) {
  set.seed(201)
  draw <- storage_generator(method, block, z, 5, 5)
  stopifnot(identical(draw(5), expected), identical(.Random.seed, state))
}
