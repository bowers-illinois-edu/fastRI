read_cases <- function(file) {
  x <- read.csv(file, colClasses = c("character", "numeric", "integer", "character", "numeric"))
  lapply(split(x, x$case), function(d) {
    stopifnot(length(unique(d$p)) == 1)
    list(y = d$y, z = d$z, b = d$b, p = d$p[1])
  })
}

summarize_times <- function(x) {
  out <- lapply(split(x, x$case), function(d) {
    time <- function(method) { median(d$seconds[d$method == method]) }
    need <- d$small[1]
    data.frame(host = d$host[1], case = d$case[1], p = d$p[1],
               small = need, peak = d$peak[1], fits2 = need > 0 && need <= 2^21,
               fits16 = need > 0 && need <= 2^24,
               map = time("map"), array = time("small"), ratio = time("map") / time("small"))
  })
  do.call(rbind, out)
}
