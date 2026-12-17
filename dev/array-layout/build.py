"""Compile the package recursion with only the smaller layout in a scratch copy."""
from pathlib import Path


def change(text, old, new):
    if text.count(old) != 1:
        raise ValueError(old)
    return text.replace(old, new)


src = Path("src")
header = (src / "exact_table.h").read_text()
header = change(header, "limit, interrupted, allocation", "limit, interrupted, allocation, bounds")
Path("exact_table.h").write_text(header)
# The earlier experiment recorded peak occupancy. Neither timed method
# here collects it, so both use the package ArrayTable as written.
narrow = Path("narrow.h").read_text()
Path("small.h").write_text(change(narrow, "  int size() const { return table.size(); }", ""))

code = (src / "exact_linear_tail.cpp").read_text()
code = change(code, '#include "exact_table.h"',
              '#include "exact_table.h"\n#include "small.h"\n#include <type_traits>')
code = change(code, "  bytes = layout.fit(budget);", """  layout.low = observed - future_max;
  layout.high = 0;
  bytes = layout.fit(budget);""")
code = change(code, "count_tail<ArrayTable>", "count_tail<NarrowTable>")
code = change(code, "            next.retain(used, total, mass, limit);", """            if constexpr (std::is_same_v<Table, NarrowTable>) {
              // At a site boundary used resets to zero. The highest sum
              // still includes all m choices in the site we just finished.
              const double best = past_max + sums.sum(0, m - left);
              next.retain(used, total - best, mass, limit);
            } else {
              next.retain(used, total, mass, limit);
            }""")
code = change(code, "  if (failure == Failure::limit) {", """  if (failure == Failure::bounds) {
    Rf_error("A retained sum fell outside the smaller array");
  }
  if (failure == Failure::limit) {""")
code = change(code, "SEXP exact_linear_tail(", 'extern "C" SEXP small_tail(')
Path("small.cpp").write_text(code)
