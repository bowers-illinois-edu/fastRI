for (enum_method in c("reviewed", "lists", "hybrid")) {
  test_that(paste(enum_method, "keeps CMRSS order across control-pair boundaries"), {
    # With three treated, the controls begin DE, CE, CD, BE, BD.
    # Reversing just the first four alphabetical pairs would start at AE.
    expected <- five_triples()
    z <- expected[, 5]
    for (width in c(4, 9, 10, 11)) {
      draw <- order_draw(enum_method, z, width)
      actual <- enum_collect(draw, 10, width, 5)
      expect_identical(actual, expected)
      # ACE is observed. Row order and a single occurrence both matter
      # when a caller recovers the original assignment from its column.
      expect_identical(which(colSums(actual != z) == 0), 5L)
    }
  })

  test_that(paste(enum_method, "matches every treated subset for small complete designs"), {
    # CMRSS uses combn() on the treated group. This reference never
    # converts from controls. Exercise more than one successive choice
    # within a subset, including equal arms and both single-unit arms.
    for (n in c(2, 5, 8, 10)) {
      for (m in seq_len(n - 1L)) {
        expected <- utils::combn(n, m, function(i) {
          as.numeric(seq_len(n) %in% i)
        })
        draw <- order_draw(enum_method, expected[, ncol(expected)], 7)
        actual <- enum_collect(draw, ncol(expected), 7, n)
        expect_identical(actual, expected, info = paste("n", n, "treated", m))
      }
    }
  })

  test_that(paste(enum_method, "starts at the correct end with two or 398 treated"), {
    # Hand-checked initial columns of the two 400-person benchmarks.
    # Neither comparison needs a matrix with all 79,800 assignments.
    pairs <- list(c(1, 2), c(1, 3), c(1, 4), c(1, 5))
    controls <- list(c(399, 400), c(398, 400), c(398, 399), c(397, 400))
    few <- vapply(pairs, function(i) { as.numeric(1:400 %in% i) }, numeric(400))
    many <- vapply(controls, function(i) { as.numeric(!1:400 %in% i) }, numeric(400))
    for (expected in list(few, many)) {
      draw <- order_draw(enum_method, expected[, 3], 3)
      expect_identical(draw(), expected[, 1:3])
      expect_identical(draw(1), expected[, 4, drop = FALSE])
    }
  })

  test_that(paste(enum_method, "reverses only the majority block"), {
    # Treat one of A,B and two of C,D,E. A and B alternate fastest.
    # Both columns around the batch break have D in control.
    expected <- treated_columns(LETTERS[1:5],
                                 c("ACD", "BCD", "ACE", "BCE", "ADE", "BDE"))
    draw <- order_draw(enum_method, expected[, 4], 3, strata = c(1, 1, 2, 2, 2))
    expect_identical(draw(), expected[, 1:3])
    expect_identical(draw(), expected[, 4:6])
    expect_null(draw())
  })

  test_that(paste(enum_method, "keeps pupils together across two different block sizes"), {
    # Six choices in the first varying district and ten in the second.
    # The last two schools are fixed, one treated and one control.
    pairs <- treated_columns(LETTERS[1:4], c("AB", "AC", "AD", "BC", "BD", "CD"))
    schools <- rbind(pairs[, rep(1:6, 10)], five_triples()[, rep(1:10, each = 6)],
                     rep(1, 60), rep(0, 60))
    district <- addNA(factor(c(rep("small", 4), rep(NA, 5), "all", "none"),
                             levels = c("none", "small", "unused", "all")))
    # The district with an explicit NA level appears first in the data.
    # Preserve factor order across districts and first appearance within.
    # School IDs decrease within districts so sorting them changes columns.
    id <- c(5, 1, 6, 2, 7, 3, 8, 4, 9, 10, 11, 1, 8, 9, 8, 10, 4, 5, 5)
    expected <- schools[id, ]
    for (width in c(5, 6, 7, 9, 10, 11)) {
      draw <- order_draw(enum_method, expected[, 29], width,
                         strata = district[id], clusters = 1e15 - id)
      actual <- enum_collect(draw, 60, width, length(id))
      expect_identical(actual, expected)
    }
  })
}
