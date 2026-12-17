# Dispatch synchronously to isolated R sessions with common seeds.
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
  source("designs.R", local = .GlobalEnv)
  invisible(run_case("warmup", studies()$sparse, 200L, 940L, 1L))
  digest::digest(file = dll, algo = "sha256")
}

run_all <- function() {
  stopifnot(any(readLines("check.log") == "finished validation tests"))
  builds <- c("baseline", "rule", "reuse")
  workers <- makePSOCKcluster(3L, outfile = "workers.log", rscript_args = "--vanilla")
  on.exit(stopCluster(workers))
  hashes <- vapply(1:3, function(i) {
    clusterCall(workers[i], start_worker, getwd(), builds[i])[[1]]
  }, character(1))
  stopifnot(!anyDuplicated(hashes))
  set.seed(1107)
  cases <- studies()
  ids <- sample(names(cases))
  # Two orders and their reversals balance every pair. Rotate which
  # build is first twice across designs.
  orders <- rbind(1:3, 3:1, c(2, 3, 1), c(1, 3, 2))
  file <- "results.csv"
  done <- 0L
  if (file.exists(file)) {
    old <- read.csv(file)
    stopifnot(all(old$binary == hashes[match(old$build, builds)]), nrow(old) %% 3 == 0)
    done <- nrow(old) / 3
  }
  index <- 0L
  for (B in c(1000L, 10000L)) {
    for (j in seq_along(ids)) {
      id <- ids[j]
      for (s in 1:4) {
        seed <- if (B == 1000L) { 940L + s } else { 944L + s }
        index <- index + 1L
        if (index <= done) {
          d <- old[3L * index - 0:2, ]
          stopifnot(all(d$id == id & d$B == B & d$seed == seed))
          next
        }
        order <- 1L + (orders[s, ] + j - 2L) %% 3L
        rows <- lapply(1:3, function(pos) {
          i <- order[pos]
          result <- clusterCall(workers[i], "run_case", id, cases[[id]], B, seed, pos)[[1]]
          result$build <- builds[i]
          result$binary <- hashes[i]
          result
        })
        all_three <- do.call(rbind, rows)
        fields <- c("labels", "sums", "rng", "hits", "ties", "hexadecimal")
        stopifnot(nrow(unique(all_three[fields])) == 1L)
        write.table(all_three, file, append = index > 1L, col.names = index == 1L,
                    row.names = FALSE, sep = ",")
      }
      cat(format(Sys.time()), B, j, "of", length(ids), id, "\n")
      flush.console()
    }
  }
}

run_all()
source("test-results.R")
cat("finished\n")
