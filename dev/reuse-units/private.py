"""Change only the scratch copy. Fail if the public code has changed."""
from pathlib import Path
import shutil

source = Path("../fastRI")
dest = Path("../private")
shutil.copytree(source, dest)
shutil.copyfile("reuse_pool.h", dest / "src/reuse_pool.h")
file = dest / "src/assignment_batch.cpp"
text = file.read_text()


def change(old, new):
    global text
    if text.count(old) != 1:
        raise ValueError("Review package changes before replacing " + old)
    text = text.replace(old, new)


change('#include "draw_output.h"', '#include "draw_output.h"\n#include "reuse_pool.h"')
change('    std::iota(pool, pool + n, 0);', """    if (sampler != Sampler::smaller) {
      std::iota(pool, pool + n, 0);
    }""")
change('    for (int i = 0; i < draws; ++i) {\n      const int j = static_cast<int>(R_unif_index(left));\n      output.set(pool[j], !controls);\n      pool[j] = pool[--left];\n    }',
       """    if (sampler == Sampler::smaller) {
      for (int i = 0; i < draws; ++i) {
        const int j = static_cast<int>(R_unif_index(left));
        output.set(reuse::take(pool, left, j), !controls);
      }
    } else {
      for (int i = 0; i < draws; ++i) {
        const int j = static_cast<int>(R_unif_index(left));
        output.set(pool[j], !controls);
        pool[j] = pool[--left];
      }
    }""")
change("""        output.set(pool[i], 1);
      }
    }""", """        output.set(pool[i], 1);
      }
    }
    // For a treated majority we need the surviving units until here.
    if (sampler == Sampler::smaller) {
      reuse::restore(pool, left, n);
    }""")
change("  unsigned* words = reinterpret_cast<unsigned*>(R_alloc(word_count, sizeof(unsigned)));",
       """  unsigned* words = reinterpret_cast<unsigned*>(R_alloc(word_count, sizeof(unsigned)));
  if (sampler == Sampler::smaller && pool_size) {
    // Each stratum starts at the beginning of this same list.
    std::iota(pool, pool + pool_size, 0);
  }""")
file.write_text(text)
