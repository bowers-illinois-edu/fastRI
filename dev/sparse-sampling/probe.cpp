#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include "sparse.h"

// Private test hooks only. The R wrappers supply valid dimensions.
extern "C" SEXP count_sets(SEXP n, SEXP k) {
  const auto count = sparse::ways(Rf_asInteger(n), Rf_asInteger(k));
  return Rf_ScalarReal(count ? double(count) : NA_REAL);
}

extern "C" SEXP decode_sets(SEXP n, SEXP k, SEXP ranks) {
  sparse::Subsets sets{};
  sets.prepare(Rf_asInteger(n), Rf_asInteger(k));
  const int size = Rf_length(ranks);
  SEXP ans = PROTECT(Rf_allocMatrix(INTSXP, size, sets.k));
  int ids[54];
  for (int i = 0; i < size; ++i) {
    const double rank = REAL(ranks)[i];
    if (!(rank >= 0 && rank < sets.count)) { Rf_error("Invalid subset number"); }
    sets.decode(sparse::Count(rank), ids);
    for (int j = 0; j < sets.k; ++j) {
      INTEGER(ans)[i + R_xlen_t(size) * j] = ids[j] + 1;
    }
  }
  UNPROTECT(1);
  return ans;
}

extern "C" SEXP probe_group(SEXP x, SEXP widths, SEXP w) {
  const int size = Rf_length(x), k = Rf_length(widths);
  const int n = INTEGER(widths)[0], bits = Rf_asInteger(w);
  sparse::Group g;
  g.prepare(n, k, bits);
  if (k != g.size || k > 30) { Rf_error("Invalid group"); }
  SEXP ans = PROTECT(Rf_allocMatrix(INTSXP, size, k));
  int ids[30];
  for (int i = 0; i < size; ++i) {
    const bool ok = g.convert(unsigned(INTEGER(x)[i]), n, bits, ids);
    for (int j = 0; j < k; ++j) {
      INTEGER(ans)[i + R_xlen_t(size) * j] = ok ? ids[j] : NA_INTEGER;
    }
  }
  UNPROTECT(1);
  return ans;
}
