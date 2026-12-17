// Storage for the same exact tail recursion. The row and column layout
// follows the Streitberg and Roehmel shift algorithm in coin. We store
// probabilities of undecided choices. See docs/codeberg.md.
#ifndef FASTRI_EXACT_TABLE_H
#define FASTRI_EXACT_TABLE_H

#include <algorithm>
#include <cstddef>
#include <map>
#include <memory>
#include <utility>

namespace {

using Probability = long double;
enum class Failure { limit, interrupted, allocation };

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

  int fit(int budget) {
    // Divide first. Even the span of two legal scores can exceed INT_MAX.
    // The two arrays are allocated only after this check succeeds.
    const int capacity = budget / (2 * sizeof(Probability)) / rows;
    if (high - low >= capacity) {
      return 0;
    }
    columns = static_cast<int>(high - low) + 1;
    return 2 * sizeof(Probability) * rows * columns;
  }
};

class MapTable {
  // The same sum at different treated counts needs different completions.
  std::map<std::pair<int, double>, Probability> data;

public:
  explicit MapTable(const Layout&) {}

  bool empty() const { return data.empty(); }

  void retain(int used, double total, Probability mass, std::size_t limit) {
    const auto key = std::make_pair(used, total);
    auto pos = data.lower_bound(key);
    if (pos != data.end() && pos->first == key) {
      pos->second += mass;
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
  double low;
  int first_row, last_row;
  std::size_t occupied = 0;

  int index(int used, double sum) const {
    return used * columns + static_cast<int>(sum - low);
  }

public:
  explicit ArrayTable(const Layout& layout)
    : data(new Probability[layout.rows * layout.columns]()),
      columns(layout.columns), low(layout.low), first_row(0), last_row(0) {}

  bool empty() const { return occupied == 0; }

  void retain(int used, double total, Probability mass, std::size_t limit) {
    Probability& cell = data[index(used, total)];
    if (cell == 0) {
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
      // A probability rounded to zero must still count toward max_states.
      cell = mass == 0 ? -1 : mass;
    } else if (cell < 0) {
      if (mass > 0) {
        cell = mass;
      }
    } else {
      cell += mass;
    }
  }

  template<class Bounds, class Visit>
  void consume(const Bounds& bounds, Visit visit) {
    // The caller knows the smallest and largest attainable sum per row.
    // Visit in map order and clear used cells for the next round.
    for (int used = first_row; used <= last_row; ++used) {
      const auto range = bounds(used);
      const int start = index(used, range.first);
      const int stop = index(used, range.second);
      for (int j = start; j <= stop; ++j) {
        const Probability mass = data[j];
        if (mass != 0) {
          data[j] = 0;
          visit(used, range.first + (j - start), mass < 0 ? 0 : mass);
        }
      }
    }
    occupied = 0;
  }
};

}  // namespace
#endif
