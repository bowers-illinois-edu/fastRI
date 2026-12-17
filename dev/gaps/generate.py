"""Generate only in a scratch directory. Keep the original tail recursion."""
from pathlib import Path
import runpy

replace = runpy.run_path("prepare.py")["replace"]
file = Path("trial.cpp")
code = file.read_text()
code = replace(code, '#include "switch.h"', '#include "predict.h"\n#include <type_traits>')
code = replace(code, "        layout.include(x, size, m);",
               "        layout.include(x, size, m);\n        run.include(x, size);")
i = code.index("      if constexpr (std::is_same_v<Table, ChangingTable>)")
j = code.index("      first = end;", i)
code = code[:i] + code[j:]

# Dispatch before the first state. No map peak or timings enter here.
i = code.index("  if (run.at == -1)")
j = code.index("\n}", i)
code = code[:i] + """  run.pick_storage(layout, budget, future_max - observed);
  if (run.method == 2) {
    return count_tail<ArrayTable>(sorted, widths, counts, blocks, observed,
                                  limit, future_min, future_max, layout, run);
  }
  if (run.method == 3) {
    return count_tail<NarrowTable>(sorted, widths, counts, blocks, observed,
                                   limit, future_min, future_max, layout, run);
  }
  return count_tail<MapTable>(sorted, widths, counts, blocks, observed,
                              limit, future_min, future_max, layout, run);""" + code[j:]
code = replace(code, "Record run{Rf_asInteger(threshold)};", """if (TYPEOF(threshold) != REALSXP || XLENGTH(threshold) != 4) {
    Rf_error("Invalid prediction rule");
  }
  Record run(REAL(threshold));""")
i = code.index("    SEXP result = PROTECT")
j = code.index("    UNPROTECT(1);", i)
code = code[:i] + """    SEXP result = PROTECT(Rf_allocVector(REALSXP, 7));
    REAL(result)[0] = p;
    REAL(result)[1] = run.bytes;
    REAL(result)[2] = run.method;
    REAL(result)[3] = run.gap;
    REAL(result)[4] = run.full;
    REAL(result)[5] = run.small;
    REAL(result)[6] = run.peak;
""" + code[j:]
file.write_text(code)
