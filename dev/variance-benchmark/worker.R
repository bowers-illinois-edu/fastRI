# The parent measures peak resident memory, including startup. All
# verification runs in another R process after timing has finished.
args <- commandArgs(TRUE)
name <- args[1]
sampler <- args[2]
B <- as.integer(args[3])
task <- args[4]
path <- args[5]
lib <- if (sampler == "private") { "../switch" } else { "../baseline" }
.libPaths(c(lib, .libPaths()))
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) == normalizePath(file.path(lib, "fastRI")))
source("variance.R")
source("designs.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
a <- study(name)
method <- if (sampler == "private") { "cpp_rule" } else { sampler }
size <- 100L
fingerprint <- function(x) {
  file <- tempfile()
  on.exit(unlink(file))
  saveRDS(x, file, compress = FALSE, version = 2)
  unname(tools::md5sum(file))
}

if (task == "verify") {
  res <- readRDS(path)
  rows <- lapply(res, function(run) {
    x <- run$out
    seed <- run$seed
    testing <- !is.null(x$values)
    verified <- 0L
    replay_rng <- first_labels <- status <- NA_character_
    if (testing) {
      set.seed(seed)
      draw <- generator(a, method, B, size)
      verified <- verify_replay(draw, a$y, a$z, x, a$block)
      replay_rng <- fingerprint(.Random.seed)
      stopifnot(replay_rng == fingerprint(run$rng))
      status <- fingerprint(as.integer(classify(x$values, x$observed)))
      set.seed(seed)
      first_labels <- fingerprint(generator(a, method, B, size)(10))
    }
    data.frame(design = name, sampler, B, task = run$task, seed,
               elapsed = run$elapsed, cpu = run$cpu, draws = x$draws,
               observed = if (testing) { x$observed } else { NA_real_ },
               ties = if (testing) { x$ties } else { NA_integer_ },
               hits = if (testing) { x$hits } else { NA_integer_ },
               p = if (testing) { x$p } else { NA_real_ },
               rng = fingerprint(run$rng), verified, replay_rng, first_labels, status)
  })
  write.csv(do.call(rbind, rows), paste0(path, ".csv"), row.names = FALSE)
} else {
  # Trigger lazy loading before measuring. Count setup of each generator
  # in both tasks and computation of the observed statistic in the test.
  invisible(run_task(a, method, 10, size, task))
  res <- lapply(901:903, function(seed) {
    invisible(gc())
    set.seed(seed)
    start <- proc.time()
    out <- run_task(a, method, B, size, task)
    dt <- proc.time() - start
    list(seed = seed, task = task, out = out, rng = .Random.seed,
         elapsed = unname(dt["elapsed"]), cpu = sum(dt[c("user.self", "sys.self")]))
  })
  saveRDS(res, path, compress = FALSE)
}
