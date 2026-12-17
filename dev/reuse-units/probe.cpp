#include <climits>
#include <numeric>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include "reuse_pool.h"

// Test the private helpers with prescribed positions, including
// choices that a short series of random draws could miss.
extern "C" SEXP exercise_pool(SEXP paths, SEXP width, SEXP capacity) {
  const int n = Rf_asInteger(width);
  const int length = Rf_asInteger(capacity);
  if (!Rf_isMatrix(paths) || TYPEOF(paths) != INTSXP || n < 1 ||
      length < n || length > INT_MAX - n || Rf_ncols(paths) > n) {
    Rf_error("Invalid test dimensions");
  }
  const int trials = Rf_nrows(paths);
  const int draws = Rf_ncols(paths);
  SEXP out = PROTECT(Rf_allocMatrix(INTSXP, trials, n + length));
  int* pool = reinterpret_cast<int*>(R_alloc(length, sizeof(int)));
  std::iota(pool, pool + length, 0);
  for (int row = 0; row < trials; ++row) {
    int left = n;
    const auto record = [out, row, trials](int col, int unit) {
      INTEGER(out)[row + R_xlen_t(trials) * col] = unit + 1;
    };
    for (int j = 0; j < draws; ++j) {
      const int choice = INTEGER(paths)[row + R_xlen_t(trials) * j];
      if (choice < 1 || choice > left) { Rf_error("Invalid test choice"); }
      record(j, reuse::take(pool, left, choice - 1));
    }
    for (int j = 0; j < left; ++j) { record(draws + j, pool[j]); }
    reuse::restore(pool, left, n);
    for (int j = 0; j < length; ++j) { record(n + j, pool[j]); }
  }
  UNPROTECT(1);
  return out;
}
