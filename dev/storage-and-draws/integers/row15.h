#ifndef FASTRI_PRIVATE_ROW15_H
#define FASTRI_PRIVATE_ROW15_H

#include <cstdint>
#include <R_ext/Random.h>

namespace row15 {
constexpr std::uint32_t range = 1u << 15;

// Lemire, Fast Random Integer Generation in an Interval, Algorithm 5.
// With uniform x in [0, 32768), each row has floor(32768 / s) accepted
// inputs. Reject the excess at the bottom of each interval. The product
// fits in 30 bits. Avoid division unless rejection is possible.
inline int convert(std::uint32_t x, std::uint32_t s) {
  const std::uint32_t product = x * s;
  const std::uint32_t low = product & (range - 1);
  if (low < s && low < range % s) {
    return -1;
  }
  return static_cast<int>(product >> 15);
}

// Both callers supply a positive number of rows and already manage R's
// random state. R's current method cannot reject more often above 16384
// within the 15-bit range. Larger ranges also need the general method.
inline int draw(int s) {
  if (s > 16384 || (s & (s - 1)) == 0) {
    return static_cast<int>(R_unif_index(s));
  }
  for (;;) {
    const auto x = static_cast<std::uint32_t>(R_unif_index(range));
    const int row = convert(x, static_cast<std::uint32_t>(s));
    if (row >= 0) {
      return row;
    }
  }
}
}  // namespace row15
#endif
