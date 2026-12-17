#ifndef FASTRI_NUMBERED_SUBSET_H
#define FASTRI_NUMBERED_SUBSET_H

#include <algorithm>
#include <bitset>
#include <cstdint>
#include <R_ext/Random.h>
#include "sampler_choice.h"

namespace {
using Rank = std::uint64_t;
constexpr int chunk = 10;

// Pascal's rule avoids rounding binomial coefficients near 2^53.
// Up to 56 units every possible subset number fits exactly in a double.
struct Tables {
  Rank ways[limit + 1][limit + 1] = {};
  unsigned masks[chunk + 1][1u << chunk] = {};

  Tables() {
    ways[0][0] = 1;
    for (int n = 1; n <= limit; ++n) {
      ways[n][0] = 1;
      for (int k = 1; k <= n; ++k) {
        ways[n][k] = ways[n - 1][k - 1] + ways[n - 1][k];
      }
    }
    // In increasing order the masks for fewer than ten units come
    // first, so we can use the same table for the last partial group.
    int next[chunk + 1] = {};
    for (unsigned mask = 0; mask < (1u << chunk); ++mask) {
      const int k = static_cast<int>(std::bitset<chunk>(mask).count());
      masks[k][next[k]++] = mask;
    }
  }
};

const Tables table;

// Number the subsets by the count j treated among the first ten units,
// then by their binary pattern, then by the subset on the remaining units.
template<typename Output>
void numbered_subset(int n, int k, Output output) {
  Rank rank = static_cast<Rank>(R_unif_index(table.ways[n][k]));
  int offset = 0;
  while (n > 0) {
    const int width = std::min(n, chunk);
    const int rest = n - width;
    int j = std::max(0, k - rest);
    for (; j <= std::min(k, width); ++j) {
      const Rank count = table.ways[width][j] * table.ways[rest][k - j];
      if (rank < count) {
        break;
      }
      rank -= count;
    }
    const Rank completions = table.ways[rest][k - j];
    output.write(offset, width, table.masks[j][rank / completions]);
    rank %= completions;
    offset += width;
    k -= j;
    n = rest;
  }
}
}  // namespace
#endif
