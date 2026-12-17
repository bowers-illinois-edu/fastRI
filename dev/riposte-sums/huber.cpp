// Compile only in the experiment. Reuse the actual draw order and subset
// algorithms without changing the package or copying them into the adapter.
#include <gmpxx.h>
#include <cmath>
#include <vector>
#include "assignment_batch.cpp"

namespace {
// Sums::set and Sums::write already add the selected unit's parts.
// Each block now gets its own segment of the output for this draw.
struct BlockTotals {
  const double* scores;
  double* row;
  const int* parts;
  const int* sizes;
  int stride;
  bool shared;
  int b = 0;
  int col = 0;
  R_xlen_t pos = 0;

  Sums block(int) {
    int width = parts[shared ? 0 : b];
    Sums out{scores + pos, row + col, nullptr, width, 0};
    pos += R_xlen_t(width) * sizes[b++];
    if (!shared) {
      col += width;
    }
    return out;
  }

  void finish(int) {
    row += stride;
    b = 0;
    col = 0;
    pos = 0;
  }
};

// Each selected unit contributes to the five study-wide sums and to
// its own block's Huber sum. Visit the set bits just once.
struct JointBlock {
  Sums five;
  Sums huber;

  void set(int i, unsigned value) const {
    five.set(i, value);
    huber.set(i, value);
  }

  void write(int offset, int width, unsigned word) const {
#if defined(__GNUC__) || defined(__clang__)
    while (word) {
      set(offset + __builtin_ctz(word), 1);
      word &= word - 1;
    }
#else
    for (int i = 0; i < width; ++i) {
      set(offset + i, (word >> i) & 1u);
    }
#endif
  }
};

struct JointTotals {
  Sums five;
  BlockTotals huber;
  int* completed;

  JointBlock block(int offset) {
    return {five.block(offset), huber.block(offset)};
  }

  void finish(int n) {
    five.finish(n);
    huber.finish(n);
    ++*completed;
  }
};

// To add a/d and b/e using the least common denominator D we need
// a*(D/d) + b*(D/e). Reuse those multipliers on every assignment.
// Pair neighbors at each level to keep the integers small until the end.
struct Pair {
  int left, right;
  mpz_class scale_left, scale_right;
};

bool combine(const double* rows, int draws, int blocks, const int* widths,
             const int* shifts, const char** den, char* text, int capacity) {
  std::vector<mpz_class> d(blocks), value(blocks);
  std::vector<Pair> pairs;
  for (int i = 0; i < blocks; ++i) {
    if (d[i].set_str(den[i], 10) || d[i] <= 0) {
      return false;
    }
  }
  for (long step = 1; step < blocks; step *= 2) {
    for (long i = 0; i + step < blocks; i += 2 * step) {
      int j = int(i + step);
      mpz_class common = lcm(d[i], d[j]);
      pairs.push_back({int(i), j, common / d[i], common / d[j]});
      d[i] = common;
    }
  }
  mpz_class digit;
  for (int draw = 0; draw < draws; ++draw) {
    for (int b = 0; b < blocks; ++b) {
      // Signed sums of individual parts are exact in doubles. Shift
      // and add in GMP because the reconstructed number can be larger.
      value[b] = rows[widths[b] - 1];
      for (int k = widths[b] - 2; k >= 0; --k) {
        digit = rows[k];
        value[b] <<= shifts[b];
        value[b] += digit;
      }
      rows += widths[b];
    }
    for (const auto& pair : pairs) {
      auto& x = value[pair.left];
      x *= pair.scale_left;
      mpz_addmul(x.get_mpz_t(), value[pair.right].get_mpz_t(),
                 pair.scale_right.get_mpz_t());
    }
    // Hexadecimal avoids repeated decimal conversion of large integers.
    // Do not allocate R objects while GMP objects need destruction.
    auto x = value[0].get_mpz_t();
    if (mpz_sizeinbase(x, 16) + 4 > size_t(capacity)) {
      return false;
    }
    char* start = text;
    if (value[0] < 0) {
      *start++ = '-';
      value[0] = -value[0];
    }
    *start++ = '0';
    *start++ = 'x';
    mpz_get_str(start, 16, x);
    text += capacity;
  }
  return true;
}
}  // namespace

extern "C" SEXP joint_draw(SEXP scores, SEXP sizes, SEXP counts, SEXP widths,
                           SEXP shifts, SEXP denominators, SEXP observed,
                           SEXP number, SEXP max_chars, SEXP five) {
  int blocks = Rf_length(sizes);
  int groups = Rf_length(widths);
  int draws = Rf_asInteger(number), capacity = Rf_asInteger(max_chars);
  int extra = observed != R_NilValue;
  if (blocks < 1 || draws < 0 || draws > INT_MAX - extra || capacity < 5 ||
      TYPEOF(scores) != REALSXP || TYPEOF(sizes) != INTSXP ||
      TYPEOF(counts) != INTSXP || TYPEOF(widths) != INTSXP ||
      TYPEOF(shifts) != INTSXP || TYPEOF(denominators) != STRSXP ||
      Rf_length(counts) != blocks || (groups != 1 && groups != blocks) ||
      Rf_length(shifts) != groups || Rf_length(denominators) != groups) {
    Rf_error("Invalid Huber inputs");
  }
  int n = 0, stride = 0, largest = 0;
  bool varies = false;
  R_xlen_t length = 0;
  const char** den = reinterpret_cast<const char**>(R_alloc(groups, sizeof(char*)));
  for (int i = 0; i < blocks; ++i) {
    int j = groups == 1 ? 0 : i;
    int m = INTEGER(sizes)[i], k = INTEGER(counts)[i], w = INTEGER(widths)[j];
    if (m < 1 || m > INT_MAX - n || k < 0 || k > m || w < 1 ||
        w > INT_MAX - stride || INTEGER(shifts)[j] < 1 || INTEGER(shifts)[j] > 53) {
      Rf_error("Invalid Huber block");
    }
    n += m;
    largest = std::max(largest, m);
    varies |= k > 0 && k < m;
    if (i == j) {
      stride += w;
      den[j] = CHAR(STRING_ELT(denominators, j));
    }
    length += R_xlen_t(w) * m;
  }
  if (length != XLENGTH(scores) ||
      (extra && (TYPEOF(observed) != REALSXP || XLENGTH(observed) != stride))) {
    Rf_error("Incorrect number of Huber parts");
  }
  const int total = draws + extra;
  auto rows = reinterpret_cast<double*>(R_alloc(R_xlen_t(total) * stride, sizeof(double)));
  std::fill_n(rows, R_xlen_t(total) * stride, 0.0);
  if (extra) {
    std::copy_n(REAL(observed), stride, rows);
  }
  auto pool = reinterpret_cast<int*>(R_alloc(largest, sizeof(int)));
  auto words = reinterpret_cast<unsigned*>(R_alloc(1 + (largest - 1) / bits, sizeof(unsigned)));
  BlockTotals output{REAL(scores), rows + extra * stride, INTEGER(widths),
                     INTEGER(sizes), stride, groups == 1};
  int completed = 0;
  SEXP other = R_NilValue;
  if (five != R_NilValue) {
    if (TYPEOF(five) != REALSXP || !Rf_isMatrix(five) ||
        Rf_ncols(five) != n || Rf_nrows(five) < 1) {
      Rf_error("Invalid matrix for the first five scores");
    }
    int columns = Rf_nrows(five);
    other = PROTECT(Rf_allocMatrix(REALSXP, draws, columns));
    auto scratch = reinterpret_cast<double*>(R_alloc(columns, sizeof(double)));
    std::fill_n(scratch, columns, 0.0);
    Sums sums{REAL(five), scratch, REAL(other), columns, draws};
    JointTotals joint{sums, output, &completed};
    draw_columns(joint, n, draws, blocks, INTEGER(sizes), INTEGER(counts), pool, words, varies);
  } else if (draws) {
    draw_columns(output, n, draws, blocks, INTEGER(sizes), INTEGER(counts), pool, words, varies);
  }
  for (R_xlen_t i = 0; i < R_xlen_t(total) * stride; ++i) {
    if (!std::isfinite(rows[i]) || std::abs(rows[i]) >= 0x1p53 ||
        rows[i] != std::trunc(rows[i])) {
      Rf_error("Expected exact integer parts");
    }
  }
  char* text = R_alloc(R_xlen_t(total) * capacity, 1);
  bool ok = false;
  try {
    ok = combine(rows, total, groups, INTEGER(widths), INTEGER(shifts), den, text, capacity);
  } catch (...) {
    ok = false;
  }
  if (!ok) {
    Rf_error("Cannot combine Huber totals");
  }
  SEXP result = PROTECT(Rf_allocVector(STRSXP, total));
  for (int j = 0; j < total; ++j) {
    SET_STRING_ELT(result, j, Rf_mkChar(text + R_xlen_t(j) * capacity));
  }
  if (five != R_NilValue) {
    SEXP answer = PROTECT(Rf_allocVector(VECSXP, 3));
    SET_VECTOR_ELT(answer, 0, other);
    SET_VECTOR_ELT(answer, 1, result);
    SET_VECTOR_ELT(answer, 2, Rf_ScalarInteger(completed));
    UNPROTECT(3);
    return answer;
  }
  UNPROTECT(1);
  return result;
}

extern "C" SEXP huber_draw(SEXP scores, SEXP sizes, SEXP counts, SEXP widths,
                           SEXP shifts, SEXP denominators, SEXP observed,
                           SEXP number, SEXP max_chars) {
  return joint_draw(scores, sizes, counts, widths, shifts, denominators,
                    observed, number, max_chars, R_NilValue);
}
