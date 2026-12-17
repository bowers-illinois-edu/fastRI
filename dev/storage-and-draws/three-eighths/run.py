"""Compare two builds using the same sampling.R as the storage study."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

if "finished tests" not in Path("build.log").read_text().splitlines():
    raise RuntimeError("Build or tests incomplete")

# Assert which fastRI was found even if another installation is available.
worker = """
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path(Sys.getenv("R_LIBS"), "fastRI")))
source("sampling.R")
"""
verify = []
tasks = [("current", "auto_test"), ("prototype", "auto_test"),
         ("current", "libcoin_test"), ("prototype", "cpp_auto"),
         ("current", "cpp_auto"), ("current", "auto_sums"),
         ("prototype", "auto_sums")]
with tempfile.TemporaryDirectory() as scratch, Path("times.csv").open("x") as log:
    writer = None
    for pos, m in enumerate((4000, 6000, 5280)):
        # Rotate the order of whole tests. Also change which build goes
        # first for returning labels or sums, independently of each other.
        tests = tasks[pos:3] + tasks[:pos]
        other = tasks[3:] if pos % 2 == 0 else [tasks[i] for i in (4, 3, 6, 5)]
        for build, task in tests + other:
            library = str(Path(build).resolve())
            os.environ["R_LIBS"] = library
            output = Path(scratch) / f"{build}-{m}-{task}.csv"
            args = ["Rscript", "--vanilla", "-e", worker, str(m), task, str(output)]
            pid = os.posix_spawnp(args[0], args, os.environ)
            _, status, usage = os.wait4(pid, 0)
            if status or usage.ru_maxrss <= 0:
                raise RuntimeError(args)
            scale = 1024**2 if sys.platform == "darwin" else 1024
            with output.open() as handle:
                rows = list(csv.DictReader(handle))
            if len(rows) != 6:
                raise RuntimeError(args)
            for row in rows:
                row["build"] = build
                row["process_peak_mib"] = round(usage.ru_maxrss / scale, 3)
                if writer is None:
                    writer = csv.DictWriter(log, list(row), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
            log.flush()
            print("timed", build, m, task, flush=True)
            if task == "auto_sums":
                verify.append((library, args + ["verify"]))
    # In a fresh process check every label and stratum count for seed
    # 901, then match ordered sums and RNG state against the timed call.
    for library, args in verify:
        os.environ["R_LIBS"] = library
        subprocess.run(args, check=True)
        print("verified", Path(library).name, args[4], flush=True)
print("finished", flush=True)
