"""Run from dev/storage-and-draws with R_LIBS set to the test installation."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

# The same single-thread settings and process peak measurement as in
# dev/exact-coin/run.py. A peak covers the entire R session for that task.
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

dest = Path(sys.argv[1])
sums_only = sys.argv[2:] == ["sums"]
dest.mkdir(exist_ok=sums_only)
filename = "sums.csv" if sums_only else "draws.csv"
cases = [100, 4800, 5000, 5200, 4000, 6000, 1000, 9000, 5280]
with tempfile.TemporaryDirectory() as scratch, (dest / filename).open("x") as log:
    writer = None
    verify = []
    for i, m in enumerate(cases):
        methods = ["cpp_auto", "auto_test", "libcoin_test", "R"]
        if m in (4800, 5200, 5280):
            methods.append("cpp_smaller")
        if sums_only:
            methods = ["auto_sums"]
        # Rotate tasks to avoid putting the same method first every time.
        pos = i % len(methods)
        streams = {}
        for task in methods[pos:] + methods[:pos]:
            output = Path(scratch) / f"{m}-{task}.csv"
            args = ["Rscript", "--vanilla", "sampling.R", str(m), task, str(output)]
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
                row["process_peak_mib"] = round(usage.ru_maxrss / scale, 3)
                if task in ("cpp_auto", "auto_test"):
                    key = (row["seed"], row["B"])
                    if streams.setdefault(key, row["rng"]) != row["rng"]:
                        raise ValueError("labels and treated sums used different RNG states")
                if writer is None:
                    writer = csv.DictWriter(log, list(row), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
            log.flush()
            if task in ("R", "cpp_auto", "cpp_smaller", "auto_sums"):
                verify.append(args + ["verify"])
            print("timed", m, task, flush=True)
    # Verification uses separate processes so their allocations do not
    # contribute to the measured peak of a timed process.
    for args in verify:
        subprocess.run(args, check=True)
        print("verified", *args[3:5], flush=True)
print("finished", flush=True)
