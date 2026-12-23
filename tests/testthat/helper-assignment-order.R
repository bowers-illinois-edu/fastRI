# Run the same examples on the reviewed prototype and both proposals.
# Only these test helpers assume names for the private method selector
# and the record of which method was chosen for each varying block.
order_draw <- function(method, z, width, ...) {
  if (method == "reviewed") {
    return(enum_batches(z, width, ...))
  }
  enum_batches(z, width, ..., method = method)
}

order_choices <- function(draw) {
  attr(draw, "block_methods", exact = TRUE)
}

# Translate hand-written treated sets to columns without ordering them.
treated_columns <- function(units, sets) {
  vapply(strsplit(sets, ""), function(s) {
    as.numeric(units %in% s)
  }, numeric(length(units)), USE.NAMES = FALSE)
}

five_triples <- function() {
  treated_columns(LETTERS[1:5], c("ABC", "ABD", "ABE", "ACD", "ACE",
                                  "ADE", "BCD", "BCE", "BDE", "CDE"))
}
