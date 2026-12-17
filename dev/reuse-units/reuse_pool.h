#ifndef FASTRI_REUSE_POOL_H
#define FASTRI_REUSE_POOL_H

namespace reuse {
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
