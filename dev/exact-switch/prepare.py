"""Build a probe in a scratch directory from the unmodified package recursion."""
from pathlib import Path
import sys

src = Path(sys.argv[1]) / "src"
if src.resolve() == Path.cwd():
    raise ValueError("Run in a separate working directory")


def replace(text, old, new):
    if text.count(old) != 1:
        raise ValueError(old)
    return text.replace(old, new)


header = (src / "exact_table.h").read_text()
for field in ["data.size()", "occupied"]:
    signature = "bool empty() const { return " + ("data.empty()" if field == "data.size()" else "occupied == 0") + "; }"
    header = replace(header, signature, signature + "\n  int size() const { return " + field + "; }")
header = replace(header, "limit, interrupted, allocation", "limit, interrupted, allocation, bounds")
Path("exact_table.h").write_text(header)

# Insert a single decision after each complete group of tied scores.
# Keep the direct map and array versions as separate template instances.
code = (src / "exact_linear_tail.cpp").read_text()
code = replace(code, '#include "exact_table.h"', '#include "exact_table.h"\n#include "switch.h"\n#include "narrow.h"')
code = replace(code, "const Layout& layout) {", "const Layout& layout, Record& run) {")
code = replace(code, "      std::swap(current, next);", """      std::swap(current, next);
      run.peak = std::max(run.peak, current.size());
      if constexpr (std::is_same_v<Table, ChangingTable>) {
        current.promote(next, layout, limit, run);
      }""")
code = replace(code, "int budget, int& bytes)", "int budget, Record& run)")
code = replace(code, "            next.retain(used, total, mass, limit);", """            if constexpr (std::is_same_v<Table, NarrowTable>) {
              // At a block boundary used resets to zero, but we still need
              // the maximum for all m units in the just-completed block.
              const double best = past_max + sums.sum(0, m - left);
              next.retain(used, total - best, mass, limit);
            } else {
              next.retain(used, total, mass, limit);
            }""")
start = code.index("  bytes = layout.fit(budget);")
stop = code.index("\n}", start)
code = code[:start] + """  if (run.at == -1) {
    // A rounded gap above 2^53 cannot pass the byte check. Comparisons
    // against the observed sum still use the original attainable totals.
    layout.low = observed - future_max;
    layout.high = 0;
    run.bytes = layout.fit(budget);
    if (run.bytes > 0) {
      return count_tail<NarrowTable>(sorted, widths, counts, blocks, observed,
                                     limit, future_min, future_max, layout, run);
    }
    return count_tail<MapTable>(sorted, widths, counts, blocks, observed,
                                limit, future_min, future_max, layout, run);
  }
  run.capacity = layout.fit(budget);
  if (run.capacity == 0) {
    return count_tail<MapTable>(sorted, widths, counts, blocks, observed,
                                limit, future_min, future_max, layout, run);
  }
  if (run.at == 0) {
    run.bytes = run.capacity;
    return count_tail<ArrayTable>(sorted, widths, counts, blocks, observed,
                                  limit, future_min, future_max, layout, run);
  }
  return count_tail<ChangingTable>(sorted, widths, counts, blocks, observed,
                                   limit, future_min, future_max, layout, run);""" + code[stop:]
code = replace(code, "SEXP exact_linear_tail(", 'extern "C" SEXP trial_tail(')
code = replace(code, "SEXP diagnostics)", "SEXP threshold)")
start = code.index("  int bytes = -1;")
stop = code.index("    UNPROTECT(1);", start)
code = code[:start] + """  Record run{Rf_asInteger(threshold)};
  try {
    const double p = upper_tail(x, n, sizes, treated, blocks, target, limit, budget, run);
    SEXP result = PROTECT(Rf_allocVector(REALSXP, 5));
    REAL(result)[0] = p;
    REAL(result)[1] = run.bytes;
    REAL(result)[2] = run.peak;
    REAL(result)[3] = run.moves;
    REAL(result)[4] = run.transferred;
""" + code[stop:]
code = replace(code, "  if (failure == Failure::limit) {", """  if (failure == Failure::bounds) {
    Rf_error("Retained sum exceeds the permitted gap");
  }
  if (failure == Failure::limit) {""")
Path("trial.cpp").write_text(code)
