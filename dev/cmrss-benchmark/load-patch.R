# Compile only the changed function from a temporary copy of CMRSS 0.2.25.
load_cmrss_patch <- function(name, patch) {
  original <- get(name, envir = asNamespace("CMRSS"), inherits = FALSE)
  path <- Sys.getenv("CMRSS_CRE_SOURCE")
  if (!file.exists(path)) {
    stop("Set CMRSS_CRE_SOURCE to the path of CMRSS 0.2.25's R/CMRSS_CRE.R")
  }
  copy <- tempfile(fileext = ".R")
  stopifnot(file.copy(path, copy))
  scope <- new.env(parent = asNamespace("CMRSS"))
  sys.source(copy, envir = scope, keep.source = FALSE)
  baseline <- scope[[name]]
  stopifnot(identical(formals(baseline), formals(original)),
            identical(body(baseline), body(original)))
  for (file in patch) {
    status <- system2("patch", c("-s", "-f", "-F0", shQuote(copy)),
                      stdin = file.path("dev/cmrss-benchmark", file))
    stopifnot(status == 0)
  }
  sys.source(copy, envir = scope, keep.source = FALSE)
  candidate <- scope[[name]]
  stopifnot(!identical(body(candidate), body(original)))
  # Keep all calls except the revised function in the installed
  # namespace. Compile before starting the timer as for installed CMRSS.
  environment(candidate) <- environment(original)
  compiler::cmpfun(candidate)
}
