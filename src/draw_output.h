#ifndef FASTRI_DRAW_OUTPUT_H
#define FASTRI_DRAW_OUTPUT_H

#include <Rinternals.h>

namespace {
// Store directly into the requested R matrix type, in original row order.
template<typename T>
struct Block {
  T* column;
  const int* rows;

  Block block(int offset) const {
    if (rows) {
      return {column, rows + offset};
    }
    return {column + offset, nullptr};
  }

  void finish(int n) {
    column += n;
  }

  void write_pair(int offset, unsigned second) const {
    set(offset, 1u - second);
    set(offset + 1, second);
  }

  void set(int i, unsigned value) const {
    column[rows ? rows[i] - 1 : i] = value;
  }

  void write(int offset, int width, unsigned word) const {
    for (int i = 0; i < width; ++i) {
      set(offset + i, (word >> i) & 1u);
    }
  }
};

// Scores arrive transposed in sampling order. Accumulate all scores
// together so every downstream comparison uses the same assignments.
struct Sums {
  const double* scores;
  double* totals;
  double* result;
  int count;
  int draws;

  Sums block(int offset) const {
    return {scores + R_xlen_t(offset) * count, totals, result, count, draws};
  }

  void write_pair(int offset, unsigned second) const {
    // Only the treated member contributes, for every score column.
    set(offset + second, 1u);
  }

  void set(int i, unsigned value) const {
    if (value) {
      const double* unit = scores + R_xlen_t(i) * count;
      if (count == 2) {
        totals[0] += unit[0];
        totals[1] += unit[1];
      } else {
        for (int k = 0; k < count; ++k) {
          totals[k] += unit[k];
        }
      }
    }
  }

  void write(int offset, int width, unsigned word) const {
#if defined(__GNUC__) || defined(__clang__)
    // Visit just the set bits. The sampler clears unused high bits.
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

  void finish(int) {
    for (int k = 0; k < count; ++k) {
      result[R_xlen_t(k) * draws] = totals[k];
      totals[k] = 0;
    }
    ++result;
  }
};

}  // namespace
#endif
