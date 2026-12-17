#ifndef FASTRI_FAIR_LABELS_H
#define FASTRI_FAIR_LABELS_H

#include <algorithm>
#include <bitset>
#include <R_ext/Random.h>

namespace {
constexpr int bits = 30;

// Each word holds up to 30 labels. Discard unused labels so that changing
// the batch size or a neighboring block cannot change the next draw.
template<bool eighths = false, typename Output>
void corrected_subset(int n, int target, unsigned* words, Output output) {
  const int length = 1 + (n - 1) / bits;
  int treated = 0;
  for (int i = 0; i < length; ++i) {
    const int width = std::min(bits, n - i * bits);
    unsigned word = static_cast<unsigned>(R_unif_index(1u << bits));
    if (eighths) {
      // The first bit must be set and at least one of two others set.
      // Three of eight triples qualify. At 60% the marks are controls.
      const unsigned b = static_cast<unsigned>(R_unif_index(1u << bits));
      const unsigned c = static_cast<unsigned>(R_unif_index(1u << bits));
      word &= b | c;
      if (target > n - target) {
        word = ~word;
      }
    }
    // Mask after complementing so scoring cannot read beyond this block.
    words[i] = word & ((1u << width) - 1);
    treated += static_cast<int>(std::bitset<bits>(words[i]).count());
  }
  // Retry ineligible proposals. Scanning forward to the next eligible
  // unit would favor units preceded by a long run of ineligible ones.
  // The target decides which labels can switch. We may need to remove
  // treated units even when they are already in the minority.
  const bool remove = treated > target;
  while (treated != target) {
    const int row = static_cast<int>(R_unif_index(n));
    unsigned& word = words[row / bits];
    const unsigned bit = 1u << (row % bits);
    if (((word & bit) != 0) == remove) {
      word ^= bit;
      treated += remove ? -1 : 1;
    }
  }
  for (int i = 0; i < length; ++i) {
    output.write(i * bits, std::min(bits, n - i * bits), words[i]);
  }
}

}  // namespace
#endif
