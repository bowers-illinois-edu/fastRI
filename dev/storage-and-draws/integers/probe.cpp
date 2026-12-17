// Private test interface. Expose one-based results and zero for rejection.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include "row15.h"

extern "C" SEXP convert15(SEXP words, SEXP bound) {
  const int s = Rf_asInteger(bound);
  if (s < 1 || s > 16384 || TYPEOF(words) != INTSXP) {
    Rf_error("Invalid conversion inputs");
  }
  const auto n = XLENGTH(words);
  SEXP out = PROTECT(Rf_allocVector(INTSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) {
    const int x = INTEGER(words)[i];
    if (x < 0 || x >= 32768) {
      Rf_error("Expected a 15-bit input");
    }
    INTEGER(out)[i] = row15::convert(x, s) + 1;
  }
  UNPROTECT(1);
  return out;
}

extern "C" SEXP draw_rows(SEXP bounds) {
  const auto n = XLENGTH(bounds);
  const int* s = INTEGER(bounds);
  for (R_xlen_t i = 0; i < n; ++i) {
    if (s[i] < 1) {
      Rf_error("Expected a positive number of rows");
    }
  }
  SEXP out = PROTECT(Rf_allocVector(INTSXP, n));
  GetRNGstate();
  for (R_xlen_t i = 0; i < n; ++i) {
    INTEGER(out)[i] = row15::draw(s[i]) + 1;
  }
  PutRNGstate();
  UNPROTECT(1);
  return out;
}
