// Daniel Steinberg's revdoor.hpp implements Knuth's Algorithm R.
// See docs/credits.md for the source and src/revdoor.h for its license.
#include "revdoor.h"
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <R_ext/Utils.h>

SEXP joint_tilt(SEXP, SEXP, SEXP, SEXP);
SEXP exact_linear_tail(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP assignment_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP pair_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP smaller_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP auto_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP grouped_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP rule_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

namespace {

void check_interrupt(void*) {
  R_CheckUserInterrupt();
}

// R errors can bypass C++ destructors. Use R_ToplevelExec to let the
// generator release its vector before we report an interrupted enumeration.
enum class Status { complete, wrong_count, interrupted, allocation_failure };

Status enumerate(const double* scores, int n, int m, int columns,
                 double* sums, int count) {
  // The initial subset is rows 0 through m-1. Keep one row of sums per
  // assignment so downstream tests can pair different scores exactly.
  for (int j = 0; j < columns; ++j) {
    const double* x = scores + static_cast<R_xlen_t>(j) * n;
    double first = 0;
    for (int i = 0; i < m; ++i) {
      first += x[i];
    }
    sums[static_cast<R_xlen_t>(j) * count] = first;
  }

  // With just one control the generator may scan nearly n positions per
  // exchange. Move the control from the last unit to each other unit.
  // Summing all n scores first could exceed the bound verified for m.
  if (m == n - 1) {
    if (count != n) {
      return Status::wrong_count;
    }
    for (int j = 0; j < columns; ++j) {
      const double* x = scores + static_cast<R_xlen_t>(j) * n;
      double* column = sums + static_cast<R_xlen_t>(j) * count;
      for (int i = 1; i < n; ++i) {
        column[i] = column[0] - x[i - 1] + x[n - 1];
      }
    }
    return Status::complete;
  }

  revdoor::combinations generator(n, m);
  int row = 1;
  int out, in;
  while (generator.step(&out, &in)) {
    if (row >= count) {
      return Status::wrong_count;
    }
    if (row % 65536 == 0 && !R_ToplevelExec(check_interrupt, nullptr)) {
      return Status::interrupted;
    }
    for (int j = 0; j < columns; ++j) {
      const double* x = scores + static_cast<R_xlen_t>(j) * n;
      double* column = sums + static_cast<R_xlen_t>(j) * count;
      // Subtract first so no intermediate sum has more than m terms.
      column[row] = column[row - 1] - x[out] + x[in];
    }
    ++row;
  }
  return row == count ? Status::complete : Status::wrong_count;
}

SEXP exact_sums(SEXP scores, SEXP treated, SEXP assignments) {
  if (!Rf_isMatrix(scores) || TYPEOF(scores) != REALSXP) {
    Rf_error("Expected a numeric score matrix");
  }
  const int n = Rf_nrows(scores);
  const int columns = Rf_ncols(scores);
  const int m = Rf_asInteger(treated);
  const int count = Rf_asInteger(assignments);
  if (m < 2 || m >= n || count < 1 || columns < 1) {
    Rf_error("Invalid dimensions for enumeration");
  }
  SEXP result = PROTECT(Rf_allocMatrix(REALSXP, count, columns));
  Status status;
  try {
    status = enumerate(REAL(scores), n, m, columns, REAL(result), count);
  } catch (...) {
    status = Status::allocation_failure;
  }
  if (status == Status::interrupted) {
    Rf_error("Enumeration interrupted");
  }
  if (status == Status::wrong_count) {
    Rf_error("Unexpected number of treatment assignments");
  }
  if (status == Status::allocation_failure) {
    Rf_error("Could not initialize the combination generator");
  }
  UNPROTECT(1);
  return result;
}

const R_CallMethodDef methods[] = {
  {"C_joint_tilt", reinterpret_cast<DL_FUNC>(&joint_tilt), 4},
  {"C_assignment_batch", reinterpret_cast<DL_FUNC>(&assignment_batch), 6},
  {"C_pair_batch", reinterpret_cast<DL_FUNC>(&pair_batch), 6},
  {"C_smaller_batch", reinterpret_cast<DL_FUNC>(&smaller_batch), 6},
  {"C_auto_batch", reinterpret_cast<DL_FUNC>(&auto_batch), 6},
  {"C_grouped_batch", reinterpret_cast<DL_FUNC>(&grouped_batch), 6},
  {"C_rule_batch", reinterpret_cast<DL_FUNC>(&rule_batch), 6},
  {"C_exact_linear_tail", reinterpret_cast<DL_FUNC>(&exact_linear_tail), 8},
  {"C_exact_rank_sums", reinterpret_cast<DL_FUNC>(&exact_sums), 3},
  {nullptr, nullptr, 0}
};

}  // namespace

extern "C" void attribute_visible R_init_fastRI(DllInfo* dll) {
  R_registerRoutines(dll, nullptr, methods, nullptr, nullptr);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
