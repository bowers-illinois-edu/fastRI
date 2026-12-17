#ifndef FASTRI_GROUPED_H
#define FASTRI_GROUPED_H

#include <algorithm>
#include <cstdint>
#include <R_ext/Memory.h>
#include <R_ext/Random.h>
#include "reuse_pool.h"
#include "sampler_choice.h"

namespace grouped {
using Count = std::uint64_t;
constexpr unsigned space = 1u << 30;

// Brackett-Rozinsky and Lemire, Algorithm 2. Multiply the remainder
// by each successive width. Reject the entire group if the final
// remainder is below 2^30 modulo the product of the widths.
struct Group {
  int size;
  unsigned threshold;

  bool convert(unsigned x, int left, int* positions) const {
    for (int j = 0; j < size; ++j) {
      const Count product = Count(x) * (left - j);
      positions[j] = int(product >> 30);
      x = unsigned(product) & (space - 1);
    }
    return x >= threshold;
  }
};

inline double single_cost(int left) {
  Count patterns = 1;
  int bits = 0;
  while (patterns < unsigned(left)) {
    patterns *= 2;
    ++bits;
  }
  // R's rejection sampler draws 16-bit pieces at 0, 16, ... up to
  // and including bits. See docs/grouped-draws.md for the calculation.
  return (1 + bits / 16) * double(patterns) / left;
}

struct Plan {
  Group* groups;
  int length;

  void prepare(int n, int k) {
    groups = reinterpret_cast<Group*>(R_alloc(k, sizeof(Group)));
    double* cost = reinterpret_cast<double*>(R_alloc(k + 1, sizeof(double)));
    cost[k] = 0;
    // At position i there are n-i units left regardless of which
    // units we chose. Include the cost of the remaining choices.
    for (int i = k - 1; i >= 0; --i) {
      const int left = n - i;
      groups[i] = {1, 0};
      cost[i] = single_cost(left) + cost[i + 1];
      Count ways = left;
      for (int size = 2; size <= k - i; ++size) {
        ways *= left - size + 1;
        if (ways > space) { break; }
        const unsigned remainder = unsigned(space % ways);
        const double total = 2.0 * space / (space - remainder) + cost[i + size];
        if (total <= cost[i]) {
          groups[i] = {size, remainder};
          cost[i] = total;
        }
      }
    }
    // Compact the chosen sequence once for the entire batch.
    length = 0;
    for (int i = 0; i < k; ) {
      const Group g = groups[i];
      groups[length++] = g;
      i += g.size;
    }
  }

  template<bool restore, class Output>
  void select(int& left, int* pool, bool controls, Output output) const {
    for (int i = 0; i < length; ++i) {
      const Group& g = groups[i];
      int positions[30];
      if (g.size == 1) {
        positions[0] = int(R_unif_index(left));
      } else {
        // No proposed position enters the shuffle until all are accepted.
        while (!g.convert(unsigned(R_unif_index(space)), left, positions)) {}
      }
      for (int j = 0; j < g.size; ++j) {
        const int pos = positions[j];
        if (restore) {
          output.set(reuse::take(pool, left, pos), 1);
        } else {
          output.set(pool[pos], !controls);
          pool[pos] = pool[--left];
        }
      }
    }
  }
};

inline Plan* prepare_plans(int blocks, const int* widths, const int* counts) {
  Plan* plans = nullptr;
  for (int b = 0; b < blocks; ++b) {
    const int n = widths[b], k = std::min(counts[b], n - counts[b]);
    // Even the final pair needs (n-k+2)*(n-k+1) possible inputs.
    // This also bounds plan sizes independently of the total study size.
    if (n <= limit || k < 2 || k == n - k || n - k > 32766) { continue; }
    if (!plans) {
      plans = reinterpret_cast<Plan*>(R_alloc(blocks, sizeof(Plan)));
      std::fill_n(plans, blocks, Plan{nullptr, 0});
    }
    plans[b].prepare(n, k);
  }
  return plans;
}
}  // namespace grouped
#endif
