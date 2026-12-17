"""Patch only temporary copies of fastRI at ca7752a."""
from pathlib import Path
import shutil

source = Path("../fastRI")
original = (source / "src/assignment_batch.cpp").read_text()


def replace(text, old, new):
    if text.count(old) != 1:
        raise ValueError("Review the package sources before replacing " + old)
    return text.replace(old, new)


def wrap_loop(text, start, stop, use):
    begin = text.index(start)
    end = text.index(stop, begin)
    loop = text[begin:end].rstrip()
    body = "\n".join("  " + line for line in loop.splitlines())
    return replace(text, loop, f"""    if (plan) {{
      {use}
    }} else {{
{body}
    }}""")


counters = """
int restored = 0, refilled = 0;

SEXP group_counts_and_reset() {
  SEXP counts = PROTECT(Rf_allocVector(INTSXP, 2));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(names, 0, Rf_mkChar("restored"));
  SET_STRING_ELT(names, 1, Rf_mkChar("refilled"));
  Rf_setAttrib(counts, R_NamesSymbol, names);
  INTEGER(counts)[0] = restored;
  INTEGER(counts)[1] = refilled;
  restored = refilled = 0;
  UNPROTECT(2);
  return counts;
}
"""


def make_build(build, trace):
    dest = Path("../src-" + build + ("-trace" if trace else ""))
    shutil.copytree(source, dest)
    for header in ["sparse.h", "grouped.h"]:
        shutil.copyfile(header, dest / "src" / header)
    code = replace(original, "namespace {", '#include "grouped.h"\n\nnamespace {')
    code = replace(code, "Output output) {\n  const Start start",
                   "Output output, const grouped::Plan* plan) {\n  const Start start")
    code = replace(code, "  // Keep pair", """  grouped::Plan* plans = nullptr;
  if (sampler == Sampler::smaller) {
    plans = reinterpret_cast<grouped::Plan*>(R_alloc(blocks, sizeof(grouped::Plan)));
    for (int b = 0; b < blocks; ++b) {
      const int width = widths[b], small = std::min(counts[b], width - counts[b]);
      if (width > limit && small > 0 && small < width - small) {
        plans[b].prepare(width, small, PLANNED);
      }
    }
  }
  // Keep pair""".replace("PLANNED", "true" if build == "planned" else "false"))
    for pos in ["offsets[i]", "offset"]:
        code = replace(code, "output.block(" + pos + "));",
                       "output.block(" + pos + "), plans ? plans + b : nullptr);")
    code = wrap_loop(code, "    for (int i = 0; i < k; ++i) {\n      const int j",
                     "    reuse::restore", "plan->select<true>(left, pool, false, output);")
    code = wrap_loop(code, "    for (int i = 0; i < draws; ++i) {",
                     "    if (controls)", "plan->select<false>(left, pool, controls, output);")
    if trace:
        # Count actual operations. No counters or extra R symbols in timed copies.
        code = replace(code, "namespace {", counters + "\nnamespace {")
        for op, count in [("std::iota(pool, pool + n, 0);", "refilled"),
                          ("reuse::restore(pool, left, n);", "restored")]:
            code = replace(code, op, op + "\n    ++" + count + ";")
        path = dest / "src/exact_rank_sums.cpp"
        reg = replace(path.read_text(), "namespace {", "SEXP group_counts_and_reset();\nnamespace {")
        reg = replace(reg, "  {nullptr, nullptr, 0}",
                      '  {"C_group_counts_and_reset", reinterpret_cast<DL_FUNC>(&group_counts_and_reset), 0},\n'
                      '  {nullptr, nullptr, 0}')
        path.write_text(reg)
    (dest / "src/assignment_batch.cpp").write_text(code)


for mode in ["greedy", "planned"]:
    make_build(mode, True)
    make_build(mode, False)
