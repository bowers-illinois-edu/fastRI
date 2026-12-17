"""Build two copies with a change confined to the cpp_smaller path."""
from pathlib import Path
import shutil

source = Path("../fastRI")
original = (source / "src/assignment_batch.cpp").read_text()


def replace(text, before, after):
    if text.count(before) != 1:
        raise ValueError("Review the changed package source before patching " + before)
    return text.replace(before, after)


for build, plan in [("numbered", "Subsets"), ("batched", "Groups")]:
    dest = Path("../src-" + build)
    shutil.copytree(source, dest)
    shutil.copyfile("sparse.h", dest / "src/sparse.h")
    text = replace(original, 'namespace {', '#include "sparse.h"\n\nnamespace {\nusing Plan = sparse::' + plan + ';')
    text = replace(text, 'Output output) {\n  const Start start', 'Output output, const Plan* plan) {\n  const Start start')
    text = replace(text, '  // Keep pair', """  Plan* plans = nullptr;
  if (sampler == Sampler::smaller) {
    plans = reinterpret_cast<Plan*>(R_alloc(blocks, sizeof(Plan)));
    for (int b = 0; b < blocks; ++b) {
      const int width = widths[b], small = std::min(counts[b], width - counts[b]);
      if (width > limit && small > 0 && small < width - small) {
        plans[b].prepare(width, small);
      }
    }
  }
  // Keep pair""")
    for pos in ["offsets[i]", "offset"]:
        text = replace(text, "output.block(" + pos + "));",
                       "output.block(" + pos + "), plans ? plans + b : nullptr);")
    if build == "numbered":
        text = replace(text, "    std::iota(pool, pool + n, 0);", """    if (plan && plan->count) {
      plan->sample(k > n - k, output);
      return;
    }
    std::iota(pool, pool + n, 0);""")
    else:
        text = replace(text, """    for (int i = 0; i < draws; ++i) {
      const int j = static_cast<int>(R_unif_index(left));
      output.set(pool[j], !controls);
      pool[j] = pool[--left];
    }""", """    if (plan) {
      plan->select(left, draws, pool, controls, output);
    } else {
      for (int i = 0; i < draws; ++i) {
        const int j = static_cast<int>(R_unif_index(left));
        output.set(pool[j], !controls);
        pool[j] = pool[--left];
      }
    }""")
    (dest / "src/assignment_batch.cpp").write_text(text)
