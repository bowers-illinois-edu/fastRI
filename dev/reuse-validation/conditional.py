"""Build a scratch package from the original source, never installed globally."""
from pathlib import Path
import shutil

dest = Path("../conditional")
shutil.copytree("../fastRI", dest, ignore=shutil.ignore_patterns("*.o", "*.so"))
shutil.copyfile("../experiment/reuse_pool.h", dest / "src/reuse_pool.h")
file = dest / "src/assignment_batch.cpp"
text = file.read_text()


def change(old, new):
    global text
    if text.count(old) != 1:
        raise ValueError("Review changed package source near " + old)
    text = text.replace(old, new)


change('#include "draw_output.h"', '#include "draw_output.h"\n#include "reuse_pool.h"')
change("using Rank = std::uint64_t;", """using Rank = std::uint64_t;

// An ordinary shuffle leaves its list out of order. The next stratum
// may expect an ordered list, even in the same assignment.
struct Pools {
  int* ordinary;
  int* restored;
};

bool eligible(int n, int k) {
  return n >= 2048 && k > 0 && 50LL * k <= n;
}""")
change("void sample_block(int n, int k, int* pool,",
       "void sample_block(int n, int k, Pools lists,")
change("const int* widths, const int* counts, int* pool,",
       "const int* widths, const int* counts, Pools pool,")
change("    std::iota(pool, pool + n, 0);", """    const bool recycle = lists.restored && eligible(n, k);
    int* pool = recycle ? lists.restored : lists.ordinary;
    if (!recycle) {
      std::iota(pool, pool + n, 0);
    }""")
change("""    for (int i = 0; i < draws; ++i) {
      const int j = static_cast<int>(R_unif_index(left));
      output.set(pool[j], !controls);
      pool[j] = pool[--left];
    }""", """    if (recycle) {
      for (int i = 0; i < draws; ++i) {
        const int j = static_cast<int>(R_unif_index(left));
        output.set(reuse::take(pool, left, j), 1);
      }
      reuse::restore(pool, left, n);
#ifdef FASTRI_TRACE
      Rprintf("%d %d\\n", n, k);
#endif
    } else {
      for (int i = 0; i < draws; ++i) {
        const int j = static_cast<int>(R_unif_index(left));
        output.set(pool[j], !controls);
        pool[j] = pool[--left];
      }
    }""")
change("  bool varies = false;", """  bool varies = false;
  int saved_size = 0;
  const bool sums = scores != R_NilValue && sampler == Sampler::smaller;""")
change("        pool_size = std::max(pool_size, width);", """        if (sums && eligible(width, k)) {
          saved_size = std::max(saved_size, width);
        } else {
          pool_size = std::max(pool_size, width);
        }""")
change("  int* pool = reinterpret_cast<int*>(R_alloc(pool_size, sizeof(int)));",
       """  Pools pool{nullptr, nullptr};
  if (pool_size) {
    pool.ordinary = reinterpret_cast<int*>(R_alloc(pool_size, sizeof(int)));
  }
  if (saved_size) {
    pool.restored = reinterpret_cast<int*>(R_alloc(saved_size, sizeof(int)));
    std::iota(pool.restored, pool.restored + saved_size, 0);
  }""")
file.write_text(text)
