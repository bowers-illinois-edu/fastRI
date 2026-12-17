#ifndef FASTRI_REUSE_POOL_H
#define FASTRI_REUSE_POOL_H

#include <algorithm>
#include <numeric>
#include <R.h>

namespace reuse {
// For cpp_smaller rank sums, k <= n / 40 means at most 2.5% treated.
// See docs/reuse-range.md for the comparison on both computers.
// Widen before multiplying so a large treated count cannot overflow.
inline bool eligible(int n, int k) {
  return n >= 2048 && k > 0 && 40LL * k <= n;
}

// An ordinary shuffle leaves its list out of order. Keep that list
// separate so the next sparse stratum always starts in unit order.
struct Pools {
  int* ordinary;
  int* restored;
};

struct Sizes {
  int ordinary = 0;
  int restored = 0;

  void include(int n, int k, bool reuse_sums) {
    int& size = reuse_sums && eligible(n, k) ? restored : ordinary;
    size = std::max(size, n);
  }

  Pools allocate() const {
    Pools lists{nullptr, nullptr};
    if (ordinary) {
      lists.ordinary = reinterpret_cast<int*>(R_alloc(ordinary, sizeof(int)));
    }
    if (restored) {
      lists.restored = reinterpret_cast<int*>(R_alloc(restored, sizeof(int)));
      std::iota(lists.restored, lists.restored + restored, 0);
    }
    return lists;
  }
};

// Only the first 'left' entries are still available. Replace the
// chosen unit with the last available one, just as in cpp_smaller.
// Save the position in the slot that has just become free.
inline int take(int* pool, int& left, int position) {
  const int unit = pool[position];
  --left;
  pool[position] = pool[left];
  pool[left] = position;
  return unit;
}

// A position saved at i is at most i. Restoring it cannot erase
// a record to the right. Repeated writes put the same unit back.
inline void restore(int* pool, int left, int width) {
  for (int i = left; i < width; ++i) {
    const int position = pool[i];
    pool[position] = position;
    pool[i] = i;
  }
}
}  // namespace reuse
#endif
