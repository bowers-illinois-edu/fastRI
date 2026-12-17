// Sample one assignment at a time, and independently within each block.
// See docs/credits.md and the R references in test-compiled-batches.R.
#include <algorithm>
#include <bitset>
#include <climits>
#include <cstdint>
#include <numeric>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Random.h>
#include <R_ext/Utils.h>
#include "draw_output.h"
#include "fair_labels.h"
#include "sampler_choice.h"
#include "reuse_pool.h"

namespace {

using Rank = std::uint64_t;
constexpr int chunk = 10;

// Pascal's rule avoids rounding binomial coefficients near 2^53.
// Up to 56 units every possible subset number fits exactly in a double.
struct Tables {
  Rank ways[limit + 1][limit + 1] = {};
  unsigned masks[chunk + 1][1u << chunk] = {};

  Tables() {
    ways[0][0] = 1;
    for (int n = 1; n <= limit; ++n) {
      ways[n][0] = 1;
      for (int k = 1; k <= n; ++k) {
        ways[n][k] = ways[n - 1][k - 1] + ways[n - 1][k];
      }
    }
    // In increasing order the masks for fewer than ten units come
    // first, so we can use the same table for the last partial group.
    int next[chunk + 1] = {};
    for (unsigned mask = 0; mask < (1u << chunk); ++mask) {
      const int k = static_cast<int>(std::bitset<chunk>(mask).count());
      masks[k][next[k]++] = mask;
    }
  }
};

const Tables table;

// Number the subsets by the count j treated among the first ten units,
// then by their binary pattern, then by the subset on the remaining units.
template<typename Output>
void numbered_subset(int n, int k, Output output) {
  Rank rank = static_cast<Rank>(R_unif_index(table.ways[n][k]));
  int offset = 0;
  while (n > 0) {
    const int width = std::min(n, chunk);
    const int rest = n - width;
    int j = std::max(0, k - rest);
    for (; j <= std::min(k, width); ++j) {
      const Rank count = table.ways[width][j] * table.ways[rest][k - j];
      if (rank < count) {
        break;
      }
      rank -= count;
    }
    const Rank completions = table.ways[rest][k - j];
    output.write(offset, width, table.masks[j][rank / completions]);
    rank %= completions;
    offset += width;
    k -= j;
    n = rest;
  }
}

template<typename Output>
void sample_block(int n, int k, reuse::Pools pools, unsigned* words,
                  Sampler sampler, Output output) {
  const Start start = start_for(n, k, sampler);
  if (k == 0 || k == n) {
    for (int i = 0; i < n; ++i) {
      output.set(i, k == n);
    }
  } else if (n <= limit) {
    numbered_subset(n, k, output);
  } else if (start == Start::eighths) {
    corrected_subset<true>(n, k, words, output);
  } else if (start == Start::fair) {
    corrected_subset(n, k, words, output);
  } else if (pools.restored && reuse::eligible(n, k)) {
    // Choose the same positions in the same order as the ordinary shuffle.
    int* pool = pools.restored;
    int left = n;
    for (int i = 0; i < k; ++i) {
      const int j = static_cast<int>(R_unif_index(left));
      output.set(reuse::take(pool, left, j), 1);
    }
    reuse::restore(pool, left, n);
  } else {
    int* pool = pools.ordinary;
    // Keep the unselected rows at the front of a reusable pool. Each
    // choice removes one row just as in sample.int without replacement.
    std::iota(pool, pool + n, 0);
    const bool smaller = sampler == Sampler::smaller || sampler == Sampler::automatic ||
                         sampler == Sampler::rule;
    const bool controls = smaller && k > n - k;
    const int draws = controls ? n - k : k;
    if (!controls) {
      for (int i = 0; i < n; ++i) {
        output.set(i, 0);
      }
    }
    int left = n;
    for (int i = 0; i < draws; ++i) {
      const int j = static_cast<int>(R_unif_index(left));
      output.set(pool[j], !controls);
      pool[j] = pool[--left];
    }
    if (controls) {
      // Each control set leaves a unique treated set. Sum its scores
      // directly because subtracting from a rounded total can lose ties.
      for (int i = 0; i < left; ++i) {
        output.set(pool[i], 1);
      }
    }
  }
}

template<typename Output>
void draw_columns(Output output, int n, int size, int blocks,
                  const int* widths, const int* counts, reuse::Pools pool,
                  unsigned* words, bool varies, int npairs, Sampler sampler) {
  // Keep pair and other block offsets in the original sampling layout.
  // The original sampler and studies without pairs need no extra storage.
  int* pairs = nullptr;
  int* others = nullptr;
  int* offsets = nullptr;
  if (npairs) {
    pairs = reinterpret_cast<int*>(R_alloc(npairs, sizeof(int)));
    others = reinterpret_cast<int*>(R_alloc(blocks - npairs, sizeof(int)));
    offsets = reinterpret_cast<int*>(R_alloc(blocks - npairs, sizeof(int)));
    int pair = 0, other = 0, offset = 0;
    for (int b = 0; b < blocks; ++b) {
      if (widths[b] == 2 && counts[b] == 1) {
        pairs[pair++] = offset;
      } else {
        offsets[other] = offset;
        others[other++] = b;
      }
      offset += widths[b];
    }
  }

  // Save R's random state before each interrupt check. No heap objects
  // with C++ destructors are live across a possible R interruption.
  const int interval = std::max(1, 1000000 / n);
  for (int j = 0; j < size; ++j) {
    if (j % interval == 0) {
      if (j && varies) {
        PutRNGstate();
      }
      R_CheckUserInterrupt();
      if (varies) {
        GetRNGstate();
      }
    }
    if (npairs) {
      // All 30-bit patterns are equally likely. Start fresh on each
      // assignment so caller-selected batch sizes cannot affect the draws.
      for (int start = 0; start < npairs; start += bits) {
        unsigned word = static_cast<unsigned>(R_unif_index(1u << bits));
        const int end = std::min(start + bits, npairs);
        for (int i = start; i < end; ++i) {
          output.write_pair(pairs[i], word & 1u);
          word >>= 1;
        }
      }
      for (int i = 0; i < blocks - npairs; ++i) {
        const int b = others[i];
        sample_block(widths[b], counts[b], pool, words, sampler, output.block(offsets[i]));
      }
    } else {
      int offset = 0;
      for (int b = 0; b < blocks; ++b) {
        sample_block(widths[b], counts[b], pool, words, sampler, output.block(offset));
        offset += widths[b];
      }
    }
    output.finish(n);
  }
  if (varies) {
    PutRNGstate();
  }
}

SEXP sample_batch(SEXP row_ids, SEXP widths, SEXP counts, SEXP columns,
                  SEXP integer_storage, SEXP scores, Sampler sampler) {
  if (TYPEOF(widths) != INTSXP || TYPEOF(counts) != INTSXP ||
      XLENGTH(widths) != XLENGTH(counts) || XLENGTH(widths) > INT_MAX) {
    Rf_error("Invalid block dimensions");
  }
  const int blocks = Rf_length(widths);
  const int size = Rf_asInteger(columns);
  if (blocks < 1 || size < 1 || (row_ids == R_NilValue && blocks != 1)) {
    Rf_error("Invalid assignment dimensions");
  }
  int n = 0, word_count = 0, npairs = 0;
  reuse::Sizes sizes;
  const bool reuse_sums = scores != R_NilValue && sampler == Sampler::smaller;
  bool varies = false;
  for (int b = 0; b < blocks; ++b) {
    const int width = INTEGER(widths)[b], k = INTEGER(counts)[b];
    if (width < 1 || width > INT_MAX - n || k < 0 || k > width) {
      Rf_error("Invalid block size or treated count");
    }
    n += width;
    if (k > 0 && k < width) {
      varies = true;
      // A block of two with fixed treatment must consume no random bits.
      if (sampler != Sampler::original && width == 2) {
        ++npairs;
      }
      if (start_for(width, k, sampler) != Start::direct) {
        word_count = std::max(word_count, 1 + (width - 1) / bits);
      } else if (width > limit) {
        sizes.include(width, k, reuse_sums);
      }
    }
  }
  const int* rows = nullptr;
  if (row_ids != R_NilValue) {
    if (TYPEOF(row_ids) != INTSXP || XLENGTH(row_ids) != n) {
      Rf_error("Invalid block indices");
    }
    rows = INTEGER(row_ids);
    // A repeated index would leave another row of the result unwritten.
    char* seen = R_alloc(n, sizeof(char));
    std::fill_n(seen, n, 0);
    for (int i = 0; i < n; ++i) {
      if (rows[i] < 1 || rows[i] > n || seen[rows[i] - 1]) {
        Rf_error("Invalid unit index");
      }
      seen[rows[i] - 1] = 1;
    }
  }
  // Only the largest varying block of each kind needs workspace.
  const reuse::Pools pool = sizes.allocate();
  unsigned* words = reinterpret_cast<unsigned*>(R_alloc(word_count, sizeof(unsigned)));
  if (scores != R_NilValue) {
    if (TYPEOF(scores) != REALSXP || !Rf_isMatrix(scores) ||
        Rf_ncols(scores) != n || Rf_nrows(scores) < 1) {
      Rf_error("Invalid score dimensions");
    }
    const int count = Rf_nrows(scores);
    double* totals = reinterpret_cast<double*>(R_alloc(count, sizeof(double)));
    std::fill_n(totals, count, 0.0);
    SEXP result = PROTECT(Rf_allocMatrix(REALSXP, size, count));
    Sums output{REAL(scores), totals, REAL(result), count, size};
    draw_columns(output, n, size, blocks, INTEGER(widths), INTEGER(counts),
                 pool, words, varies, npairs, sampler);
    UNPROTECT(1);
    return result;
  }
  const bool integers = Rf_asLogical(integer_storage) == TRUE;
  SEXP result = PROTECT(Rf_allocMatrix(integers ? INTSXP : REALSXP, n, size));
  if (integers) {
    draw_columns(Block<int>{INTEGER(result), rows}, n, size, blocks, INTEGER(widths),
                 INTEGER(counts), pool, words, varies, npairs, sampler);
  } else {
    draw_columns(Block<double>{REAL(result), rows}, n, size, blocks, INTEGER(widths),
                 INTEGER(counts), pool, words, varies, npairs, sampler);
  }
  UNPROTECT(1);
  return result;
}
}  // namespace

SEXP assignment_batch(SEXP rows, SEXP widths, SEXP counts, SEXP columns,
                      SEXP integers, SEXP scores) {
  return sample_batch(rows, widths, counts, columns, integers, scores, Sampler::original);
}

SEXP pair_batch(SEXP rows, SEXP widths, SEXP counts, SEXP columns,
                SEXP integers, SEXP scores) {
  return sample_batch(rows, widths, counts, columns, integers, scores, Sampler::pairs);
}

SEXP smaller_batch(SEXP rows, SEXP widths, SEXP counts, SEXP columns,
                   SEXP integers, SEXP scores) {
  return sample_batch(rows, widths, counts, columns, integers, scores, Sampler::smaller);
}

SEXP auto_batch(SEXP rows, SEXP widths, SEXP counts, SEXP columns,
                SEXP integers, SEXP scores) {
  return sample_batch(rows, widths, counts, columns, integers, scores, Sampler::automatic);
}

SEXP rule_batch(SEXP rows, SEXP widths, SEXP counts, SEXP columns,
                SEXP integers, SEXP scores) {
  return sample_batch(rows, widths, counts, columns, integers, scores, Sampler::rule);
}
