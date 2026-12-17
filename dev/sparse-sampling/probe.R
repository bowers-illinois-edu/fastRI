dyn.load(paste0("probe", .Platform$dynlib.ext))
ways <- function(n, k) {
  stopifnot(n > 0, k >= 1, k <= n / 2)
  .Call("count_sets", n, k)
}
decode <- function(n, k, ranks) {
  stopifnot(!is.na(ways(n, k)))
  .Call("decode_sets", n, k, as.double(ranks))
}
positions <- function(x, widths, bits) {
  stopifnot(length(widths) >= 2, all(diff(widths) == -1), min(widths) >= 2,
            bits >= 1, bits <= 30, all(x >= 0 & x < 2^bits))
  .Call("probe_group", as.integer(x), as.integer(widths), bits)
}
