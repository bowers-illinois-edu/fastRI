set -eu
mkdir ../repeat
cp designs.R worker.R start.sh check.log ../repeat
sed -e 's/for (B in c(1000L, 10000L))/for (B in 1000L)/' -e '/^source("test-results.R")/d' run.R > ../repeat/run.R
(cd ../repeat && sh start.sh >run.log 2>&1)
cp ../repeat/results.csv repeat-laptop.csv
Rscript --vanilla -e '
  d <- subset(read.csv("results.csv"), B == 1000)
  r <- read.csv("repeat-laptop.csv")
  fields <- setdiff(names(d), "elapsed")
  stopifnot(nrow(r) == 300L, all(r$elapsed > 0), identical(d[fields], r[fields]))
  source("test-routes.R")
  no <- studies()$none
  stopifnot(length(trace_draws(no$widths, no$counts)) == 0)
  print(aggregate(1000 * elapsed ~ build, subset(r, id == "none"), median))
'

set -eu
mkdir ../repeat10
cp designs.R worker.R start.sh check.log ../repeat10
sed -e 's/for (B in c(1000L, 10000L))/for (B in 10000L)/' -e '/^source("test-results.R")/d' run.R > ../repeat10/run.R
(cd ../repeat10 && sh start.sh >run.log 2>&1)
cp ../repeat10/results.csv repeat10-laptop.csv
Rscript --vanilla -e '
  d <- subset(read.csv("results.csv"), B == 10000)
  rownames(d) <- NULL
  r <- read.csv("repeat10-laptop.csv")
  fields <- setdiff(names(d), "elapsed")
  stopifnot(nrow(r) == 300L, all(r$elapsed > 0), identical(d[fields], r[fields]))
  source("test-routes.R")
  no <- studies()$none
  stopifnot(length(trace_draws(no$widths, no$counts)) == 0)
  print(aggregate(1000 * elapsed ~ build, subset(r, id == "none"), median))
'
