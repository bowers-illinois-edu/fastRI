// Standalone development probe. The R wrapper validates the original
// scores and supplies the partition of row numbers and treatment counts.
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <string>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

using Integer = std::int64_t;

extern "C" SEXP compress_blocks(SEXP score, SEXP blocks, SEXP counts) {
  const int size = Rf_length(blocks);
  const double* values = REAL(score);
  auto* offset = reinterpret_cast<Integer*>(R_alloc(size, sizeof(Integer)));
  Integer spacing = 0;
  for (int b = 0; b < size; ++b) {
    const SEXP rows = VECTOR_ELT(blocks, b);
    const int n = Rf_length(rows);
    if (INTEGER(counts)[b] == 0 || INTEGER(counts)[b] == n) { continue; }
    // When spacing >= 2, the reduced magnitude cannot exceed the
    // original because the anchor is at least as close to zero.
    const int* ids = INTEGER(rows);
    Integer anchor = Integer(values[ids[0] - 1]);
    for (int j = 1; j < n; ++j) {
      const Integer x = Integer(values[ids[j] - 1]);
      if (std::abs(x) < std::abs(anchor)) { anchor = x; }
    }
    offset[b] = anchor;
    for (int j = 0; j < n; ++j) {
      // Convert before subtracting. Each input fits in 53 bits but
      // their difference might need 54.
      const Integer diff = Integer(values[ids[j] - 1]) - anchor;
      spacing = std::gcd(spacing, diff);
      if (spacing == 1) { break; }
    }
    if (spacing == 1) { break; }
  }
  SEXP output = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP reduced = PROTECT(Rf_allocVector(REALSXP, Rf_length(score)));
  for (int b = 0; b < size; ++b) {
    const SEXP rows = VECTOR_ELT(blocks, b);
    const int n = Rf_length(rows);
    const int m = INTEGER(counts)[b];
    for (int j = 0; j < n; ++j) {
      const int i = INTEGER(rows)[j] - 1;
      if (m == 0 || m == n || spacing == 0) {
        REAL(reduced)[i] = 0;
      } else if (spacing == 1) {
        REAL(reduced)[i] = values[i];
      } else {
        REAL(reduced)[i] = double((Integer(values[i]) - offset[b]) / spacing);
      }
    }
  }
  SET_VECTOR_ELT(output, 0, reduced);
  // Preserve a diagnostic spacing above R's whole-number range as text.
  if (spacing > (Integer(1) << 53)) {
    SET_VECTOR_ELT(output, 1, Rf_mkString(std::to_string(spacing).c_str()));
  } else {
    SET_VECTOR_ELT(output, 1, Rf_ScalarReal(double(spacing)));
  }
  UNPROTECT(2);
  return output;
}
