#ifndef FASTRI_SPARSE_H
#define FASTRI_SPARSE_H
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <R_ext/Memory.h>
#include <R_ext/Random.h>

namespace sparse {
using Count = std::uint64_t;
constexpr Count maximum = Count(1) << 53;

// Use zero for an unsupported count. We only count the smaller arm.
// C(n-k+i,i) grows at least as fast as 2^i while i <= k <= n/2,
// so we return by i=54. Even maximum*i fits in 64 bits.
inline Count ways(int n, int k) {
  Count x = 1;
  for (int i = 1; i <= k; ++i) {
    const Count factor = n - k + i;
    if (x > maximum * i / factor) {
      return 0;
    }
    x = x * factor / i;
  }
  return x;
}

// See Kruchinin et al. (2022) for the order by largest unit.
// Use Pascal's rule once per stratum per call. No table for pairs.
struct Subsets {
  int n, k;
  Count count;
  Count* table;

  void prepare(int size, int draws) {
    n = size;
    k = draws;
    count = ways(n, k);
    if (!count || k <= 2) {
      return;
    }
    table = reinterpret_cast<Count*>(R_alloc(std::size_t(n) * (k - 1), sizeof(Count)));
    // Row j holds C(i,j) for 0 <= i < n, starting at j=2.
    for (int j = 2; j <= k; ++j) {
      Count* row = table + (j - 2) * n;
      row[0] = 0;
      for (int i = 1; i < n; ++i) {
        row[i] = row[i - 1] + (j == 2 ? Count(i - 1) : row[i - 1 - n]);
      }
    }
  }

  static Count pairs(Count i) {
    return i * (i - 1) / 2;
  }

  // Return zero-based units in increasing order. For a largest
  // unit i there are C(i,j) earlier sets of size j.
  void decode(Count rank, int* ids) const {
    int end = n;
    for (int j = k; j > 2; --j) {
      const Count* row = table + (j - 2) * n;
      end = int(std::upper_bound(row + j - 1, row + end, rank) - row) - 1;
      ids[j - 1] = end;
      rank -= row[end];
    }
    if (k >= 2) {
      // Invert i*(i-1)/2, then check the boundary with integers.
      int i = int((1 + std::sqrt(1.0 + 8.0 * rank)) / 2);
      while (pairs(i) > rank) { --i; }
      while (pairs(i + 1) <= rank) { ++i; }
      ids[1] = i;
      rank -= pairs(i);
    }
    ids[0] = int(rank);
  }

  template<class Output>
  void sample(bool controls, Output output) const {
    int ids[54];
    decode(Count(R_unif_index(double(count))), ids);
    if (controls) {
      // Direct sums preserve ties even if the grand total rounds.
      int next = 0;
      for (int i = 0; i < n; ++i) {
        const bool omit = next < k && i == ids[next];
        output.set(i, !omit);
        next += omit;
      }
    } else {
      for (int i = 0; i < n; ++i) { output.set(i, 0); }
      for (int j = 0; j < k; ++j) { output.set(ids[j], 1); }
    }
  }
};

// Brackett-Rozinsky and Lemire, Algorithm 2. For a rejected
// input none of the proposed positions may enter the shuffle.
struct Group {
  int size;
  unsigned threshold;

  void prepare(int left, int draws, int bits) {
    const Count space = Count(1) << bits;
    Count product = 1;
    size = 0;
    while (size < draws && product * (left - size) <= space) {
      product *= left - size;
      ++size;
    }
    // A single direct R draw also handles left > 2^bits.
    if (size == 0) { size = 1; }
    threshold = unsigned(space % product);
  }

  bool convert(unsigned x, int left, int bits, int* positions) const {
    for (int j = 0; j < size; ++j) {
      const Count product = Count(x) * (left - j);
      positions[j] = int(product >> bits);
      x = unsigned(product) & ((1u << bits) - 1);
    }
    return x >= threshold;
  }
};

struct Groups {
  Group* groups;
  void prepare(int n, int k) {
    groups = reinterpret_cast<Group*>(R_alloc(k, sizeof(Group)));
    int index = 0;
    while (k) {
      Group& g = groups[index++];
      g.prepare(n, k, 30);
      n -= g.size;
      k -= g.size;
    }
  }

  template<class Output>
  void select(int& left, int draws, int* pool, bool controls, Output output) const {
    int index = 0;
    while (draws) {
      const Group& g = groups[index++];
      int choices[30];
      if (g.size == 1) {
        choices[0] = int(R_unif_index(left));
      } else {
        do {
          const unsigned x = unsigned(R_unif_index(1u << 30));
          if (g.convert(x, left, 30, choices)) { break; }
        } while (true);
      }
      for (int j = 0; j < g.size; ++j) {
        const int pos = choices[j];
        output.set(pool[pos], !controls);
        pool[pos] = pool[--left];
      }
      draws -= g.size;
    }
  }
};
}  // namespace sparse
#endif
