// Include the generated code so the trace observes the actual decision.
// Only the test library has printing enabled.
#include <cstring>
#define FASTRI_TRACE
#include "../conditional/src/assignment_batch.cpp"

extern "C" SEXP trace_draws(SEXP sizes, SEXP counts, SEXP score, SEXP method) {
  int n = 0;
  for (int i = 0; i < Rf_length(sizes); ++i) {
    const int size = INTEGER(sizes)[i];
    if (size < 1 || size > INT_MAX - n) { Rf_error("Invalid width"); }
    n += size;
  }
  const char* name = CHAR(STRING_ELT(method, 0));
  Sampler sampler = Sampler::smaller;
  if (std::strcmp(name, "cpp") == 0) { sampler = Sampler::original; }
  if (std::strcmp(name, "cpp_pairs") == 0) { sampler = Sampler::pairs; }
  if (std::strcmp(name, "cpp_auto") == 0) { sampler = Sampler::automatic; }
  if (std::strcmp(name, "cpp_rule") == 0) { sampler = Sampler::rule; }
  SEXP rows = PROTECT(Rf_allocVector(INTSXP, n));
  std::iota(INTEGER(rows), INTEGER(rows) + n, 1);
  SEXP values = PROTECT(Rf_asLogical(score) ? Rf_allocMatrix(REALSXP, 1, n) : R_NilValue);
  if (values != R_NilValue) { std::fill_n(REAL(values), n, 1.0); }
  SEXP columns = PROTECT(Rf_ScalarInteger(2));
  SEXP integers = PROTECT(Rf_ScalarLogical(TRUE));
  SEXP result = sample_batch(rows, sizes, counts, columns, integers, values, sampler);
  UNPROTECT(4);
  return result;
}
