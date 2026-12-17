"""Reuse the existing temporary probe. Only edit its generated trial.cpp."""
from pathlib import Path
import runpy

previous = runpy.run_path("prepare.py")
replace = previous["replace"]
file = Path("trial.cpp")
code = file.read_text()
code = replace(code, '#include "switch.h"\n#include "narrow.h"',
               '#include "narrow.h"\n#include "occupancy.h"')
code = replace(code, "if constexpr (std::is_same_v<Table, ChangingTable>) {\n"
                     "        current.promote(next, layout, limit, run);",
"""++run.layers;
      if constexpr (std::is_same_v<Table, Adaptive<ArrayTable>> ||
                    std::is_same_v<Table, Adaptive<NarrowTable>>) {
        // When a block is complete, used resets to zero. Its maximum
        // still includes all m treated units from the completed block.
        current.promote(next, layout, limit, run, [&](int used) {
          return past_max + sums.sum(0, other == 0 ? m : used);
        });""")
code = replace(code, "              next.retain(used, total - best, mass, limit);",
"""              next.retain(used, total - best, mass, limit);
            } else if constexpr (std::is_same_v<Table, Adaptive<NarrowTable>>) {
              const double offset = next.shifted() ? past_max + sums.sum(0, m - left) : 0;
              next.retain(used, total - offset, mass, limit);""")

i = code.index("  if (run.at == -1)")
j = code.index("\n}", i)
code = code[:i] + """  if (run.narrow) {
    layout.low = observed - future_max;
    layout.high = 0;
  }
  run.prepare(layout, budget);
  if (!run.capacity) {
    return count_tail<MapTable>(sorted, widths, counts, blocks, observed,
                                limit, future_min, future_max, layout, run);
  }
  if (run.at == 0) {
    run.bytes = run.capacity;
    if (run.narrow) {
      return count_tail<NarrowTable>(sorted, widths, counts, blocks, observed,
                                     limit, future_min, future_max, layout, run);
    }
    return count_tail<ArrayTable>(sorted, widths, counts, blocks, observed,
                                  limit, future_min, future_max, layout, run);
  }
  if (run.narrow) {
    return count_tail<Adaptive<NarrowTable>>(sorted, widths, counts, blocks, observed,
                                             limit, future_min, future_max, layout, run);
  }
  return count_tail<Adaptive<ArrayTable>>(sorted, widths, counts, blocks, observed,
                                          limit, future_min, future_max, layout, run);""" + code[j:]
code = replace(code, "Record run{Rf_asInteger(threshold)};", """if (TYPEOF(threshold) != INTSXP || XLENGTH(threshold) != 3) {
    Rf_error("Invalid switching parameters");
  }
  const int* rule = INTEGER(threshold);
  Record run{rule[0], rule[1], rule[2] != 0};""")
code = replace(code, "Rf_allocVector(REALSXP, 5)", "Rf_allocVector(REALSXP, 8)")
code = replace(code, "REAL(result)[4] = run.transferred;", """REAL(result)[4] = run.transferred;
    REAL(result)[5] = run.cells;
    REAL(result)[6] = run.at;
    REAL(result)[7] = run.layer;""")
file.write_text(code)
