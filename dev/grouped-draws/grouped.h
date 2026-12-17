#ifndef FASTRI_GROUPED_H
#define FASTRI_GROUPED_H

#include "sparse.h"
#include "reuse_pool.h"

namespace grouped {
// Brackett-Rozinsky and Lemire's conversion comes from sparse.h.
// Keep R's Rejection sampler for single choices and all random bits.
constexpr unsigned space = 1u << 30;

inline double single_cost(int left) {
  sparse::Count patterns = 1;
  int bits = 0;
  while (patterns < unsigned(left)) {
    patterns *= 2;
    ++bits;
  }
  // R's rbits loop visits 0, 16, ... up to and including bits.
  return (1 + bits / 16) * double(patterns) / left;
}

struct Plan {
  sparse::Group* groups;
  int length;

  void prepare(int n, int k, bool planned) {
    groups = reinterpret_cast<sparse::Group*>(R_alloc(k, sizeof(sparse::Group)));
    length = 0;
    if (planned) {
      // After i choices only the number of units left affects future
      // costs. Store the best next group in slot i. Never sort units.
      double* cost = reinterpret_cast<double*>(R_alloc(k + 1, sizeof(double)));
      cost[k] = 0;
      for (int i = k - 1; i >= 0; --i) {
        const int left = n - i;
        int best = 1;
        cost[i] = single_cost(left) + cost[i + 1];
        sparse::Count ways = left;
        for (int size = 2; size <= k - i; ++size) {
          ways *= left - size + 1;
          if (ways > space) { break; }
          const double calls = 2.0 * space / (space - space % ways);
          const double total = calls + cost[i + size];
          if (total <= cost[i]) {
            best = size;
            cost[i] = total;
          }
        }
        groups[i].prepare(left, best, 30);
      }
    }
    // Compact in place. We can overwrite earlier entries once we have
    // chosen the groups to visit. The greedy plan needs no cost table.
    for (int i = 0; i < k; ) {
      if (planned) {
        groups[length] = groups[i];
      } else {
        groups[length].prepare(n - i, k - i, 30);
      }
      i += groups[length].size;
      ++length;
    }
  }

  template<bool restore, class Output>
  void select(int& left, int* pool, bool controls, Output output) const {
    for (int i = 0; i < length; ++i) {
      const sparse::Group& g = groups[i];
      int positions[30];
      if (g.size == 1) {
        positions[0] = int(R_unif_index(left));
      } else {
        // A failed conversion must leave earlier choices untouched.
        while (!g.convert(unsigned(R_unif_index(space)), left, 30, positions)) {}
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
}  // namespace grouped
#endif
