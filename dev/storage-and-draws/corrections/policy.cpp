#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include "policy.h"

extern "C" SEXP policy_for(SEXP sizes) {
  const auto n = XLENGTH(sizes);
  const int* s = INTEGER(sizes);
  SEXP out = PROTECT(Rf_allocVector(INTSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) {
    if (s[i] < 1) {
      Rf_error("Expected a positive number of rows");
    }
    INTEGER(out)[i] = corrections::threshold(s[i]);
  }
  UNPROTECT(1);
  return out;
}
