// Storage for the same exact tail recursion. The row and column layout
// follows the Streitberg and Roehmel shift algorithm in coin. We store
// probabilities of undecided choices. See docs/codeberg.md.
#ifndef FASTRI_EXACT_TABLE_H
#define FASTRI_EXACT_TABLE_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <utility>

namespace {

using Probability = long double;
enum class Failure { limit, interrupted, allocation, bounds, numerical };

// Zero is log(1), and a rounded ordinary zero still occupies a state.
// Positive infinity is outside both domains.
constexpr Probability vacant = std::numeric_limits<Probability>::infinity();

inline Probability add_mass(Probability a, Probability b, bool log_p) {
  if (!log_p) {
    return a + b;
  }
  // Only the empty accumulator can be -Inf. Each transition is feasible.
  if (a < b) {
    std::swap(a, b);
  }
  return a + std::log1p(std::exp(b - a));
}

struct Layout {
  int rows = 1;
  double low = 0;
  double high = 0;
  int columns = 0;

  // A partial choice can include up to m positive scores and no negative
  // scores, or vice versa. Bounds on final sums alone would miss these.
  void include(const double* x, int n, int m) {
    rows = std::max(rows, m + 1);
    for (int i = 0; i < m; ++i) {
      high += std::max(0.0, x[i]);
      low += std::min(0.0, x[n - 1 - i]);
    }
  }

  int fit(int budget, double distance) {
    // Divide first. Even the span of two legal scores can exceed INT_MAX.
    // The two arrays are allocated only after this check succeeds.
    const int capacity = budget / (2 * sizeof(Probability)) / rows;
    // Keep the original map decision even if a shorter row would fit.
    // A map can be faster when few of the possible sums occur.
    if (high - low >= capacity || distance < 0 || distance > high - low) {
      return 0;
    }
    // Two partial choices in the same row have the same completions.
    // If one trails the best by more than maximum minus observed,
    // no completion can reach the observation. Keep equality for ties.
    columns = static_cast<int>(distance) + 1;
    return 2 * sizeof(Probability) * rows * columns;
  }
};

class MapTable {
  // The same sum at different treated counts needs different completions.
  std::map<std::pair<int, double>, Probability> data;

public:
  explicit MapTable(const Layout&) {}

  bool empty() const { return data.empty(); }

  void retain(int used, double total, Probability mass, std::size_t limit,
              bool log_p) {
    const auto key = std::make_pair(used, total);
    auto pos = data.lower_bound(key);
    if (pos != data.end() && pos->first == key) {
      pos->second = add_mass(pos->second, mass, log_p);
    } else {
      if (data.size() >= limit) {
        throw Failure::limit;
      }
      data.emplace_hint(pos, key, mass);
    }
  }

  template<class Bounds, class Visit>
  void consume(const Bounds&, Visit visit) {
    for (const auto& state : data) {
      visit(state.first.first, state.first.second, state.second);
    }
    data.clear();
  }
};

class ArrayTable {
  std::unique_ptr<Probability[]> data;
  int columns;
  int first_row, last_row;
  std::size_t occupied = 0;

  // Put the best sum last so that we still add in increasing sum order.
  int last_column(int used) const {
    return (used + 1) * columns - 1;
  }

public:
  explicit ArrayTable(const Layout& layout)
    : data(new Probability[layout.rows * layout.columns]),
      columns(layout.columns), first_row(0), last_row(0) {
    std::fill_n(data.get(), layout.rows * columns, vacant);
  }

  bool empty() const { return occupied == 0; }

  void retain(int used, double distance, Probability mass, std::size_t limit,
              bool log_p) {
    if (distance < 0 || distance >= columns) {
      throw Failure::bounds;
    }
    Probability& cell = data[last_column(used) - static_cast<int>(distance)];
    if (cell == vacant) {
      if (occupied == limit) {
        throw Failure::limit;
      }
      if (occupied == 0) {
        first_row = last_row = used;
      } else {
        first_row = std::min(first_row, used);
        last_row = std::max(last_row, used);
      }
      ++occupied;
      cell = mass;
    } else {
      cell = add_mass(cell, mass, log_p);
    }
  }

  template<class Bounds, class Visit>
  void consume(const Bounds& bounds, Visit visit) {
    // The caller knows the smallest and largest attainable sum per row.
    // Visit in map order and clear used cells for the next round.
    for (int used = first_row; used <= last_row; ++used) {
      const auto range = bounds(used);
      const int stop = last_column(used);
      const int span = static_cast<int>(range.second - range.first);
      const int start = stop - std::min(columns - 1, span);
      for (int j = start; j <= stop; ++j) {
        const Probability mass = data[j];
        if (mass != vacant) {
          data[j] = vacant;
          visit(used, range.second - (stop - j), mass);
        }
      }
    }
    occupied = 0;
  }
};

}  // namespace
#endif
