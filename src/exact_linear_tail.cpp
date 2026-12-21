// Exact one-sided randomization probabilities for fixed integer scores.
// See docs/assignment-lattice.md for the connection to Mehta, Patel and
// Senchaudhuri (1992). We also count all completions once success is certain.
#include <algorithm>
#include <climits>
#include <cmath>
#include <functional>
#include "exact_table.h"
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>

namespace {

void check_interrupt(void*) {
  R_CheckUserInterrupt();
}

void poll() {
  // Let the tables release their memory before returning control to R.
  if (!R_ToplevelExec(check_interrupt, nullptr)) {
    throw Failure::interrupted;
  }
}

// We need sums of at most m consecutive scores in decreasing order.
// A prefix across ALL units could lose digits when m is small. Restart
// every m scores so each stored sum satisfies the bound checked in R.
// A requested range then occupies at most two consecutive pieces.
struct ScoreSums {
  int m;
  std::vector<double> prefix;

  void prepare(const double* x, int n, int treated) {
    m = treated;
    prefix.resize(n);
    for (int i = 0; i < n; ++i) {
      prefix[i] = x[i];
      if (i % m != 0) {
        prefix[i] += prefix[i - 1];
      }
    }
  }

  double sum(int start, int count) const {
    if (count == 0) {
      return 0;
    }
    const int end = start + count;
    const int offset = start % m;
    if (offset == 0) {
      return prefix[end - 1];
    }
    const int available = m - offset;
    if (count <= available) {
      return prefix[end - 1] - prefix[start - 1];
    }
    const double first = prefix[start + available - 1] - prefix[start - 1];
    return first + prefix[end - 1];
  }
};

// Given the earlier choices, the remaining treated units are a uniform
// subset. The hypergeometric probability counts all choices among tied
// units, even when the total number of assignments overflows a double.
Probability weight(int take, int tied, int other, int needed, bool log_p) {
  if (tied == 1) {
    const int total = other + 1;
    const int favorable = take == 1 ? needed : total - needed;
    const Probability p = static_cast<Probability>(favorable) / total;
    return log_p ? std::log(p) : p;
  }
  return Rf_dhyper(take, tied, other, needed, log_p);
}

template<class Table, bool log_p>
double count_tail(const std::vector<double>& sorted, const int* widths,
                  const int* counts, int blocks, double observed, int limit,
                  double future_min, double future_max, const Layout& layout) {
  double past_min = 0, past_max = 0;
  ScoreSums sums;
  Table current(layout), next(layout);
  current.retain(0, 0, log_p ? 0 : 1, limit, log_p);
  Probability accepted = log_p ? -vacant : 0;
  Probability rejected = -vacant;
  unsigned work = 0;
  int start = 0;
  for (int b = 0; b < blocks && !current.empty(); ++b) {
    const double* x = sorted.data() + start;
    const int size = widths[b], m = counts[b];
    start += size;
    // Keep constant contributions in both bounds throughout. They
    // cannot change which choices reach the observed sum.
    if (m == 0 || m == size || x[0] == x[size - 1]) {
      continue;
    }
    sums.prepare(x, size, m);
    future_min -= sums.sum(size - m, m);
    future_max -= sums.sum(0, m);

    for (int first = 0; first < size && !current.empty();) {
      int end = first + 1;
      while (end < size && x[end] == x[first]) {
        ++end;
      }
      const int tied = end - first;
      const int other = size - end;
      // Among the first scores processed, take the smallest or largest
      // 'used' scores. Completed strata contribute their own extrema.
      const auto bounds = [&](int used) {
        return std::make_pair(past_min + sums.sum(first - used, used),
                              past_max + sums.sum(0, used));
      };
      current.consume(bounds, [&](int treated, double partial, Probability prior) {
        const int needed = m - treated;
        const int least = std::max(0, needed - other);
        const int most = std::min(tied, needed);
        for (int take = least; take <= most; ++take) {
          if (++work % 65536 == 0) {
            poll();
          }
          const int left = needed - take;
          const double total = partial + take * x[first];
          // Both comparisons use attainable sums. Distinct differences
          // from a common maximum can round to the same number.
          const bool miss = total + sums.sum(end, left) + future_max < observed;
          if (miss && !log_p) {
            continue;
          }
          Probability mass = prior;
          if (least != most) {
            const Probability w = weight(take, tied, other, needed, log_p);
            if (!std::isfinite(w)) {
              throw Failure::numerical;
            }
            mass = log_p ? prior + w : prior * w;
          }
          if (miss) {
            // Strictly below the observation. Ties enter accepted only.
            rejected = add_mass(rejected, mass, true);
          } else if (total + sums.sum(size - left, left) + future_min >= observed) {
            accepted = add_mass(accepted, mass, log_p);
          } else {
            // Once the stratum is complete the next one starts at zero.
            const int used = other == 0 ? 0 : m - left;
            if (std::is_same<Table, ArrayTable>::value) {
              // At a block boundary used resets to zero, but the best
              // sum still includes all m choices in this block.
              const double best = past_max + sums.sum(0, m - left);
              next.retain(used, best - total, mass, limit, log_p);
            } else {
              next.retain(used, total, mass, limit, log_p);
            }
          }
        }
      });
      std::swap(current, next);
      first = end;
    }
    past_min += sums.sum(size - m, m);
    past_max += sums.sum(0, m);
  }
  if (!std::isfinite(accepted)) {
    throw Failure::numerical;
  }
  if (!log_p) {
    return static_cast<double>(std::min(accepted, 1.0L));
  }
  // The all-qualifying case returned before building the tables.
  // Use the smaller mass to avoid cancellation when P is nearly one.
  if (!std::isfinite(rejected) || std::min(accepted, rejected) >= 0) {
    throw Failure::numerical;
  }
  return static_cast<double>(accepted <= rejected ? accepted :
                             std::log1p(-std::exp(rejected)));
}

double upper_tail(const double* scores, int n, const int* widths,
                  const int* counts, int blocks, double observed, int limit,
                  int budget, int& bytes, bool log_p) {
  Layout layout;
  std::vector<double> sorted(scores, scores + n);
  double future_min = 0;
  double future_max = 0;
  int start = 0;
  for (int b = 0; b < blocks; ++b) {
    double* x = sorted.data() + start;
    const int size = widths[b], m = counts[b];
    if (m > 0 && m < size) {
      std::sort(x, x + size, std::greater<double>());
      if (x[0] != x[size - 1]) {
        layout.include(x, size, m);
      }
    }
    future_min = std::accumulate(x + size - m, x + size, future_min);
    future_max = std::accumulate(x, x + m, future_max);
    start += size;
    if (b % 4096 == 0) {
      poll();
    }
  }
  if (future_min >= observed) {
    return log_p ? 0 : 1;
  }

  bytes = layout.fit(budget, future_max - observed);
  const auto evaluate = [&](auto scale) {
    constexpr bool logs = decltype(scale)::value;
    if (bytes > 0) {
      return count_tail<ArrayTable, logs>(sorted, widths, counts, blocks, observed,
                                          limit, future_min, future_max, layout);
    }
    return count_tail<MapTable, logs>(sorted, widths, counts, blocks, observed,
                                      limit, future_min, future_max, layout);
  };
  if (log_p) {
    return evaluate(std::true_type{});
  }
  // Keep ordinary arithmetic for common tails. Below this threshold
  // repeat in logs before rounding once, leaving ample headroom for
  // loss of small component masses even before the sum is subnormal.
  const double p = evaluate(std::false_type{});
  return p < 1e-250 ? std::exp(evaluate(std::true_type{})) : p;
}

}  // namespace

SEXP exact_linear_tail(SEXP score, SEXP widths, SEXP counts, SEXP observed,
                       SEXP max_states, SEXP max_bytes, SEXP diagnostics, SEXP log_p) {
  if (TYPEOF(score) != REALSXP || XLENGTH(score) > INT_MAX ||
      TYPEOF(widths) != INTSXP || TYPEOF(counts) != INTSXP ||
      XLENGTH(widths) != XLENGTH(counts) || XLENGTH(widths) > XLENGTH(score)) {
    Rf_error("Invalid score or block dimensions");
  }
  const int n = Rf_length(score), blocks = Rf_length(widths);
  const int* sizes = INTEGER(widths);
  const int* treated = INTEGER(counts);
  int remaining = n;
  for (int b = 0; b < blocks; ++b) {
    if (sizes[b] < 1 || sizes[b] > remaining ||
        treated[b] < 0 || treated[b] > sizes[b]) {
      Rf_error("Invalid block size or treated count");
    }
    remaining -= sizes[b];
  }
  const int limit = Rf_asInteger(max_states);
  const int budget = Rf_asInteger(max_bytes);
  if (budget < 0) {
    Rf_error("Invalid array budget");
  }
  const double target = Rf_asReal(observed);
  if (remaining != 0 || blocks == 0 || limit < 1 || !R_FINITE(target)) {
    Rf_error("Invalid threshold, block dimensions or max_states");
  }

  const double* x = REAL(score);
  // The R wrapper checks the score range. Reject nonfinite inputs here
  // as well because NaN would invalidate the ordering used by std::sort.
  for (int i = 0; i < n; ++i) {
    if (!R_FINITE(x[i]) || x[i] != std::trunc(x[i])) {
      Rf_error("Scores must be finite whole numbers");
    }
  }
  Failure failure;
  int bytes = -1;  // No table needed if all assignments qualify.
  try {
    const double p = upper_tail(x, n, sizes, treated, blocks, target,
                                limit, budget, bytes, Rf_asLogical(log_p) == TRUE);
    if (Rf_asLogical(diagnostics) != TRUE) {
      return Rf_ScalarReal(p);
    }
    SEXP result = PROTECT(Rf_allocVector(REALSXP, 2));
    REAL(result)[0] = p;
    REAL(result)[1] = bytes;
    UNPROTECT(1);
    return result;
  } catch (Failure reason) {
    failure = reason;
  } catch (...) {
    failure = Failure::allocation;
  }
  if (failure == Failure::numerical) {
    Rf_error("Could not resolve the exact tail probability");
  }
  if (failure == Failure::bounds) {
    Rf_error("A retained sum fell outside the exact tail array");
  }
  if (failure == Failure::limit) {
    Rf_error("Exact tail calculation would exceed max_states");
  }
  if (failure == Failure::interrupted) {
    Rf_error("Exact tail calculation interrupted");
  }
  Rf_error("Could not allocate memory for the exact tail calculation");
}
