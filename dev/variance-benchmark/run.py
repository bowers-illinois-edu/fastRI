"""Run from a fresh benchmark directory with two local fastRI libraries."""
import csv
import os
from pathlib import Path
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

if "finished tests" not in Path("check.log").read_text():
    raise RuntimeError("Run check.sh before timing")

# All three seeds share a process. Keep the task, design, draw count
# and package fixed in that process. Use separate processes for replay.
work = Path("measured")
work.mkdir()
with open("results.csv", "x") as dest:
    writer = None
    session = 0
    for i, design in enumerate(("complete", "pairs", "other", "mixed")):
        methods = ["cpp_rule", "private", "cpp_auto", "cpp_smaller", "cpp", "R"]
        if design != "complete":
            methods.append("cpp_pairs")
        for j, count in enumerate(("1000", "10000")):
            order = methods if j == 0 else methods[::-1]
            for k, method in enumerate(order):
                tasks = ["labels", "test"]
                if (i + j + k) % 2:
                    tasks.reverse()
                for task in tasks:
                    session += 1
                    path = str(work / f"{session}.rds")
                    cmd = ["Rscript", "--vanilla", "worker.R", design, method, count]
                    args = cmd + [task, path]
                    pid = os.posix_spawnp(args[0], args, os.environ)
                    _, status, usage = os.wait4(pid, 0)
                    if status or usage.ru_maxrss <= 0:
                        raise RuntimeError(args)
                    scale = 1024**2 if sys.platform == "darwin" else 1024
                    subprocess.run(cmd + ["verify", path], check=True)
                    with open(path + ".csv") as handle:
                        rows = list(csv.DictReader(handle))
                    if len(rows) != 3:
                        raise RuntimeError(path)
                    for row in rows:
                        row.update(session=session, peak_mib=round(usage.ru_maxrss / scale, 3))
                        if writer is None:
                            writer = csv.DictWriter(dest, list(row), lineterminator="\n")
                            writer.writeheader()
                        writer.writerow(row)
                    dest.flush()
                    print(session, design, method, count, task, "verified", flush=True)
subprocess.run(["Rscript", "--vanilla", "test-results.R"], check=True)
print("finished", flush=True)
