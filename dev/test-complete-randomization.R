# From fastperm's root, run Rscript dev/test-complete-randomization.R
# The installed packages may predate the whole-number functions. Use the
# sibling sources in a fresh R session so no installation is overwritten.
library(testthat)
for (path in c("../RIQITE", "../CMRSS_jake", ".")) {
  pkgload::load_all(path, export_all = FALSE, helpers = FALSE)
  message(path, " at ", system2("git", c("-C", path, "rev-parse", "--short", "HEAD"),
                                stdout = TRUE))
  # Include uncommitted R files, which are under development in both forks.
  files <- list.files(file.path(path, "R"), pattern = "[.]R$", full.names = TRUE)
  print(tools::md5sum(files))
}
test_dir("dev/complete-randomization", reporter = "summary", stop_on_failure = TRUE)
