# Start one isolated R session per installation. Dispatch synchronously
# so only one worker is computing at a time, including replay.
library(parallel)
source("designs.R")

start_worker <- function(root, build) {
  setwd(root)
  lib <- normalizePath(file.path("..", build))
  .libPaths(c(lib, .libPaths()))
  library(fastRI)
  dll <- getLoadedDLLs()[["fastRI"]][["path"]]
  stopifnot(startsWith(normalizePath(dll), paste0(lib, "/fastRI/")))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  source("worker.R", local = .GlobalEnv)
  # Compile hot R functions before measuring any design.
  invisible(run_case(100L, 10L, 1000L, 900L, 1L, c("test", "labels")))
  digest::digest(file = dll, algo = "sha256")
}

run_all <- function() {
  if (!any(readLines("check.log") == "finished worker tests")) {
    stop("Run the tests in the two scratch installations first.")
  }
  builds <- c("baseline", "reuse")
  workers <- makePSOCKcluster(2L, outfile = "workers.log", rscript_args = "--vanilla")
  on.exit(stopCluster(workers))
  hashes <- vapply(1:2, function(i) {
    clusterCall(workers[i], start_worker, getwd(), builds[i])[[1]]
  }, character(1))
  stopifnot(hashes[1] != hashes[2])
  set.seed(1103)
  grid <- designs()
  grid <- grid[sample.int(nrow(grid)), ]
  file <- "results.csv"
  done <- 0L
  if (file.exists(file)) {
    old <- read.csv(file)
    stopifnot(all(old$binary == hashes[match(old$build, builds)]),
              nrow(old) %% 4 == 0)
    done <- nrow(old) / 4
  }
  index <- 0L
  for (B in c(1000L, 10000L)) {
    for (j in seq_len(nrow(grid))) {
      n <- grid$n[j]
      m <- grid$m[j]
      for (s in 1:4) {
        seed <- if (B == 1000L) { 910L + s } else { 914L + s }
        index <- index + 1L
        if (index <= done) {
          d <- old[4L * index - 0:3, ]
          stopifnot(all(d$n == n & d$m == m & d$B == B & d$seed == seed))
          next
        }
        order <- if ((j + s) %% 2 == 0) { 1:2 } else { 2:1 }
        tasks <- if (s <= 2) { c("labels", "test") } else { c("test", "labels") }
        rows <- lapply(1:2, function(pos) {
          i <- order[pos]
          result <- clusterCall(workers[i], "run_case", n, m, B, seed, pos, tasks)[[1]]
          result$build <- builds[i]
          result$binary <- hashes[i]
          result
        })
        both <- do.call(rbind, rows)
        stopifnot(nrow(unique(both[c("labels", "sums", "rng")])) == 1L)
        write.table(both, file, append = index > 1L, col.names = index == 1L,
                    row.names = FALSE, sep = ",")
      }
      cat(format(Sys.time()), B, j, "of", nrow(grid), "n", n, "treated", m, "\n")
      flush.console()
    }
  }
}

run_all()
source("test-results.R")
cat("finished\n")
