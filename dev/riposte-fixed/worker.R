# Run measurement and verification in separate R processes.
source("compare.R")
args <- commandArgs(TRUE)
mode <- args[1]
design <- args[2]
method <- args[3]
B <- as.integer(args[4])
seed <- as.integer(args[5])
path <- args[6]
host <- Sys.getenv("FASTRI_HOST")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
stopifnot(host %in% c("laptop", "koelsch"))
if (design == "complete") {
  sizes <- 500
  treated <- 175
} else if (design == "mixed") {
  sizes <- c(2, 5, 7, 60, 70, 356)
  treated <- c(1, 2, 4, 30, 63, 5)
} else {
  stopifnot(design == "blocks")
  sizes <- rep(50, 100)
  treated <- rep(25, 100)
}
block <- factor(rep(seq_along(sizes), sizes)[order(sequence(sizes))])
z <- as.integer(ave(seq_along(block), block, FUN = seq_along) <= treated[block])
layout <- paste(paste(rowsum(matrix(z), block)[, 1], tabulate(block), sep = "/"),
                collapse = " ")
# Use recorded hundredths with ties. Outcomes stay fixed across seeds.
set.seed(63)
y <- (sample.int(301L, length(z), replace = TRUE) - 151L) / 100
if (mode == "time") {
  invisible(compare_test(y[1:50], rep(1:0, 25), factor(rep(1, 50)), 30L,
                         method, decimals = 2L))
  invisible(gc())
  set.seed(seed)
  ans <- compare_test(y, z, block, B, method, decimals = 2L)
  ans$rng <- .Random.seed
  saveRDS(ans, path, compress = FALSE)
} else {
  stopifnot(mode == "verify")
  # Register length.bigz and as.character.bigz before reading the sums.
  # In a fresh R process length() otherwise counts serialized bytes.
  stopifnot(requireNamespace("gmp", quietly = TRUE))
  a <- readRDS(path)
  hash <- function(x) { digest::digest(x, algo = "sha256", serializeVersion = 2) }
  fractions <- function(s) { list(as.character(s$num), as.character(s$den)) }
  # Hash every signed sum and every quadratic before ranking. Serialize
  # integers as digits to avoid depending on GMP's in-memory layout.
  pieces <- lapply(a$pieces, function(p) { list(p$pieces, as.character(p$den)) })
  input <- hash(list(y, z, block, pieces))
  rng <- hash(a$rng)
  results <- hash(list(lapply(a$sums, fractions), fractions(a$q), a$q$kept,
                       a$components, a$p.value))
  minima <- apply(a$components, 1L, min)
  hits <- sum(minima <= minima[1])
  stopifnot(a$p.value == hits / (B + 1), length(a$sums) == 6,
            all(vapply(a$sums, function(s) { length(s$num) == B + 1 }, logical(1))),
            length(a$q$num) == B + 1, ncol(a$components) == 7)
  row <- data.frame(host, design, method, seed, B, layout, input, rng, hash = results,
                    max_batch = a$max_batch, rows = nrow(a$components),
                    representations = length(a$sums), outer_hits = hits, p = a$p.value,
                    elapsed = a$elapsed, as.list(a$times))
  write.csv(row, paste0(path, ".csv"), row.names = FALSE)
}
