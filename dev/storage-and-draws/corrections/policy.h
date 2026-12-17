#ifndef FASTRI_PRIVATE_POLICY_H
#define FASTRI_PRIVATE_POLICY_H
#include <cstdint>
#include <R_ext/Random.h>

namespace corrections {
constexpr int range = 32768;

// On a common scale of 32768 inputs, R assigns range/power to each
// row. Change methods only if another complete set of n fits.
inline int threshold(int n) {
  if (n > range / 2 || (n & (n - 1)) == 0) {
    return -1;
  }
  int power = 1;
  while (power < n) {
    power *= 2;
  }
  return range / n > range / power ? range % n : -1;
}

// Lemire, Fast Random Integer Generation in an Interval, Algorithm 5.
// In contrast to direct selection, the size and threshold stay fixed
// for every correction. The product fits in 30 bits.
inline int row(int n, int cutoff) {
  if (cutoff < 0) {
    return static_cast<int>(R_unif_index(n));
  }
  for (;;) {
    const auto x = static_cast<std::uint32_t>(R_unif_index(range));
    const std::uint32_t product = x * n;
    if ((product & (range - 1)) >= static_cast<std::uint32_t>(cutoff)) {
      return static_cast<int>(product >> 15);
    }
  }
}
}  // namespace corrections
#endif
