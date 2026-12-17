# The runner builds a private library before launching the R processes.
whole_tail_count <- local({
  dll <- dyn.load(Sys.getenv("WHOLE_TAIL_LIB"))
  symbol <- getNativeSymbolInfo("whole_tail_count", PACKAGE = dll)
  function(sorted, observed) {
    .Call(symbol, sorted, observed)
  }
})

cpp_share <- function(stat.null, stat.min) {
  whole_tail_count(stat.null$sorted, stat.min) / length(stat.null$ascending)
}
