"""Count actual operations in a temporary package copy, away from the source tree."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import os

root = Path(__file__).resolve().parents[2]


def patch(path, old, new):
    text = path.read_text()
    if text.count(old) != 1:
        raise RuntimeError(f"Check {path} for changes to {old}")
    path.write_text(text.replace(old, new))


counters = """
int restored = 0, plan_count = 0;

SEXP group_counts_and_reset() {
  SEXP counts = PROTECT(Rf_allocVector(INTSXP, 2));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(names, 0, Rf_mkChar("plans"));
  SET_STRING_ELT(names, 1, Rf_mkChar("restored"));
  Rf_setAttrib(counts, R_NamesSymbol, names);
  INTEGER(counts)[0] = plan_count;
  INTEGER(counts)[1] = restored;
  restored = plan_count = 0;
  UNPROTECT(2);
  return counts;
}
"""
with tempfile.TemporaryDirectory() as work:
    pkg = Path(work, "fastRI")
    pkg.mkdir()
    for name in ["DESCRIPTION", "NAMESPACE", "LICENSE"]:
        shutil.copy(root / name, pkg)
    for name in ["R", "man", "src"]:
        shutil.copytree(root / name, pkg / name, ignore=shutil.ignore_patterns("*.o", "*.so"))
    src = pkg / "src"
    patch(src / "assignment_batch.cpp", '#include "grouped.h"',
          counters + '\n#include "grouped.h"')
    patch(src / "grouped.h", "plans[b].prepare(n, k);",
          "++plan_count;\n    plans[b].prepare(n, k);")
    patch(src / "assignment_batch.cpp", "reuse::restore(pool, left, n);",
          "reuse::restore(pool, left, n);\n    ++restored;")
    reg = src / "exact_rank_sums.cpp"
    patch(reg, "namespace {", "SEXP group_counts_and_reset();\nnamespace {")
    patch(reg, "  {nullptr, nullptr, 0}",
          '  {"C_group_counts_and_reset", reinterpret_cast<DL_FUNC>(&group_counts_and_reset), 0},\n'
          '  {nullptr, nullptr, 0}')
    lib = Path(work, "lib")
    lib.mkdir()
    subprocess.run(["R", "CMD", "INSTALL", "-l", str(lib), str(pkg)], check=True)
    env = dict(os.environ, R_LIBS=str(lib), TESTTHAT_EDITION="3")
    subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_name("test-package.R"))],
                   check=True, env=env)
