#include "grouped.h"
#include <cstring>

// Use the actual sampler's plan for the exhaustive comparisons in R.
extern "C" SEXP group_plan(SEXP n, SEXP k, SEXP method) {
  grouped::Plan plan{};
  const char* name = CHAR(STRING_ELT(method, 0));
  plan.prepare(Rf_asInteger(n), Rf_asInteger(k), std::strcmp(name, "planned") == 0);
  SEXP ans = PROTECT(Rf_allocVector(INTSXP, plan.length));
  for (int i = 0; i < plan.length; ++i) {
    INTEGER(ans)[i] = plan.groups[i].size;
  }
  UNPROTECT(1);
  return ans;
}
