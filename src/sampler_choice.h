#ifndef FASTRI_SAMPLER_CHOICE_H
#define FASTRI_SAMPLER_CHOICE_H

#include <algorithm>

namespace {
enum class Sampler { original, pairs, smaller, automatic, rule, grouped };
enum class Start { direct, fair, eighths };
constexpr int limit = 56;

// Use the same decision to size the workspace and to draw a block.
// The fraction cutoffs are timing choices (docs/sampler-switching.md).
// A different start changes the seeded draws, so keep cpp_auto separate.
Start start_for(int n, int k, Sampler sampler) {
  if (n <= limit) {
    return Start::direct;
  }
  // Widen before multiplying to compare exact fractions even for large n.
  const long long minority = std::min(k, n - k);
  if (sampler == Sampler::rule) {
    if (100 * minority < 32LL * n) {
      return Start::direct;
    }
    return 100 * minority <= 43LL * n ? Start::eighths : Start::fair;
  }
  if (k == n - k || (sampler == Sampler::automatic && 20 * minority >= 9LL * n)) {
    return Start::fair;
  }
  return Start::direct;
}
}  // namespace
#endif
