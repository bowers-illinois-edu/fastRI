#include <Rcpp.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <bitset>
#include <climits>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

namespace {
using Rank = std::uint64_t;
// Through 56 rows all binomial coefficients fit exactly in an R double.
constexpr int limit = 56;
constexpr int chunk = 10;

struct Tables {
  Rank ways[limit + 1][limit + 1] = {};
  std::vector<unsigned> masks[chunk + 1];

  Tables() {
    for (int n = 0; n <= limit; ++n) {
      ways[n][0] = 1;
      for (int k = 1; k <= n; ++k) {
        ways[n][k] = ways[n-1][k-1] + ways[n-1][k];
      }
    }
    // For a shorter last group, the masks that fit come first.
    for (unsigned mask = 0; mask < (1u << chunk); ++mask) {
      int count = 0;
      for (unsigned bits = mask; bits; bits &= bits - 1) {
        ++count;
      }
      masks[count].push_back(mask);
    }
  }
};

const Tables table;

void check_design(int n, int k) {
  if (n < 1 || n > limit || k < 0 || k > n) {
    Rcpp::stop("Expected 1 to 56 rows and a feasible treated count");
  }
}

// Split the rank into a choice on the next ten rows and a rank for
// the remaining rows. Each pair of choices occurs exactly once.
template<class Consumer>
void visit_masks(int n, int k, Rank rank, Consumer consume) {
  int offset = 0;
  while (n > 0) {
    const int width = std::min(n, chunk);
    const int rest = n - width;
    int j = std::max(0, k - rest);
    for (; j <= std::min(k, width); ++j) {
      const Rank count = table.ways[width][j] * table.ways[rest][k-j];
      if (rank < count) {
        break;
      }
      rank -= count;
    }
    const Rank completions = table.ways[rest][k-j];
    const unsigned mask = table.masks[j][rank / completions];
    rank %= completions;
    consume(offset, width, mask);
    k -= j;
    n = rest;
    offset += width;
  }
}

struct WriteColumn {
  double* column;
  const int* rows;

  void operator()(int offset, int width, unsigned mask) const {
    for (int i = 0; i < width; ++i) {
      const int row = rows ? rows[offset + i] - 1 : offset + i;
      column[row] = (mask >> i) & 1u;
    }
  }
};

Rank draw_rank(int n, int k) {
  // Fixed blocks keep their treatment without advancing the stream.
  const Rank count = table.ways[n][k];
  return count == 1 ? 0 : static_cast<Rank>(R_unif_index(count));
}

// Both consumers visit selected rows in block order. In particular, a
// direct sum must not depend on the order in which we selected the rows.
struct Sampler {
  std::vector<int> pool;
  std::vector<unsigned> masks;
  bool fair_bits;

  explicit Sampler(bool use_bits) : fair_bits(use_bits) {}

  // Each word gives 30 independent fair labels under uniform sampling.
  // Clear the unused bits before counting. Never reuse them on a later
  // draw, so the end of a batch cannot change the random stream.
  template<class Consumer>
  void balanced(int n, Consumer consume) {
    constexpr int bits = 30;
    const int words = 1 + (n - 1) / bits;
    masks.resize(words);
    int treated = 0;
    for (int j = 0; j < words; ++j) {
      const int width = std::min(bits, n - j * bits);
      const unsigned word = static_cast<unsigned>(R_unif_index(1u << bits));
      masks[j] = word & ((1u << width) - 1);
      treated += static_cast<int>(std::bitset<bits>(masks[j]).count());
    }

    // Retrying a uniform proposal gives every eligible row the same
    // chance to switch. Scanning forward to the next eligible row would
    // favor rows after long runs of ineligible ones.
    const bool remove = treated > n / 2;
    while (treated != n / 2) {
      const int row = static_cast<int>(R_unif_index(n));
      unsigned& word = masks[row / bits];
      const unsigned bit = 1u << (row % bits);
      if (((word & bit) != 0) == remove) {
        word ^= bit;
        treated += remove ? -1 : 1;
      }
    }
    for (int j = 0; j < words; ++j) {
      consume(j * bits, std::min(bits, n - j * bits), masks[j]);
    }
  }

  template<class Consumer>
  void sample(int n, int k, Consumer consume) {
    if (fair_bits && k == n - k) {
      balanced(n, consume);
      return;
    }
    if (n <= limit) {
      visit_masks(n, k, draw_rank(n, k), consume);
      return;
    }

    // Large blocks need no count of possible subsets. Keep the active
    // rows at the front of the pool, as in sample.int() without replacement.
    // Reuse the buffers across columns. Fixed blocks need no random draws.
    masks.assign(1 + (n - 1) / chunk, k == n ? (1u << chunk) - 1 : 0u);
    if (k > 0 && k < n) {
      pool.resize(n);
      std::iota(pool.begin(), pool.end(), 0);
      int left = n;
      for (int i = 0; i < k; ++i) {
        const int j = static_cast<int>(R_unif_index(left));
        const int row = pool[j];
        pool[j] = pool[--left];
        masks[row / chunk] |= 1u << (row % chunk);
      }
    }
    for (int offset = 0; offset < n; ) {
      const int width = std::min(chunk, n - offset);
      consume(offset, width, masks[offset / chunk]);
      offset += width;
    }
  }
};

// Use the same sequence of additions for the observed assignment and
// every draw. Even a repeat of the observed assignment can miss a tie
// if we sum one in row order and the other in block order.
void add_treated(double& sum, const double* y, int width, unsigned mask) {
  for (int i = 0; i < width; ++i) {
    sum += ((mask >> i) & 1u) * y[i];
  }
}

void check_blocks(R_xlen_t length, Rcpp::IntegerVector widths,
                  Rcpp::IntegerVector counts, int size) {
  if (widths.size() != counts.size() || size < 0 || length > INT_MAX) {
    Rcpp::stop("Invalid dimensions");
  }
  R_xlen_t total = 0;
  for (R_xlen_t b = 0; b < widths.size(); ++b) {
    if (widths[b] < 1 || counts[b] < 0 || counts[b] > widths[b]) {
      Rcpp::stop("Invalid block size or treated count");
    }
    total += widths[b];
  }
  if (total != length) {
    Rcpp::stop("Invalid block sizes");
  }
}
}

// [[Rcpp::export]]
Rcpp::NumericMatrix decode_ranks(int n, int k, Rcpp::NumericVector ranks) {
  check_design(n, k);
  if (ranks.size() > INT_MAX) {
    Rcpp::stop("Too many columns");
  }
  Rcpp::NumericMatrix result(n, ranks.size());
  for (R_xlen_t i = 0; i < ranks.size(); ++i) {
    const double r = ranks[i];
    if (!R_finite(r) || r < 0 || r >= table.ways[n][k] || r != std::floor(r)) {
      Rcpp::stop("Invalid zero-based subset rank");
    }
    visit_masks(n, k, static_cast<Rank>(r), WriteColumn{result.begin() + n * i, nullptr});
  }
  return result;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix rank_columns(Rcpp::IntegerVector rows, Rcpp::IntegerVector widths,
                                 Rcpp::IntegerVector counts, int size, bool fair_bits = false) {
  const R_xlen_t total = rows.size();
  check_blocks(total, widths, counts, size);
  for (int row : rows) {
    if (row < 1 || row > total) {
      Rcpp::stop("Invalid row");
    }
  }
  Rcpp::NumericMatrix result(total, size);
  Sampler sampler(fair_bits);
  for (int col = 0; col < size; ++col) {
    Rcpp::checkUserInterrupt();
    int offset = 0;
    for (R_xlen_t b = 0; b < widths.size(); ++b) {
      const int n = widths[b], k = counts[b];
      sampler.sample(n, k, WriteColumn{result.begin() + total * col, rows.begin() + offset});
      offset += n;
    }
  }
  return result;
}

// [[Rcpp::export(rng = false)]]
double observed_sum(Rcpp::NumericVector y, Rcpp::IntegerVector z,
                    Rcpp::IntegerVector widths) {
  if (y.size() != z.size()) {
    Rcpp::stop("Expected one outcome per unit");
  }
  double sum = 0;
  R_xlen_t offset = 0;
  for (int n : widths) {
    if (n < 1 || n > y.size() - offset) {
      Rcpp::stop("Invalid block size");
    }
    while (n > 0) {
      const int width = std::min(n, chunk);
      unsigned mask = 0;
      for (int i = 0; i < width; ++i) {
        mask |= static_cast<unsigned>(z[offset + i]) << i;
      }
      add_treated(sum, y.begin() + offset, width, mask);
      offset += width;
      n -= width;
    }
  }
  if (offset != y.size()) {
    Rcpp::stop("Incomplete blocks");
  }
  return sum;
}

// [[Rcpp::export]]
Rcpp::NumericVector rank_sums(Rcpp::NumericVector y, Rcpp::IntegerVector widths,
                              Rcpp::IntegerVector counts, int size, bool fair_bits = false) {
  check_blocks(y.size(), widths, counts, size);
  Rcpp::NumericVector result(size);
  Sampler sampler(fair_bits);
  for (int col = 0; col < size; ++col) {
    Rcpp::checkUserInterrupt();
    double sum = 0;
    const double* block = y.begin();
    for (R_xlen_t b = 0; b < widths.size(); ++b) {
      const int n = widths[b], k = counts[b];
      sampler.sample(n, k, [&](int offset, int width, unsigned mask) {
        add_treated(sum, block + offset, width, mask);
      });
      block += n;
    }
    result[col] = sum;
  }
  return result;
}
