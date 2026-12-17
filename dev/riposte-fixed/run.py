"""Run paired methods in alternating order, with isolated memory measurements."""
import csv
import os
from pathlib import Path
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS",
            "OMP_NUM_THREADS"):
    os.environ[key] = "1"
runner = ["Rscript", "--vanilla"]
subprocess.run(runner + ["test-fixed.R"], check=True)


def measure(design, method, size, seed, index):
    path = f"measured/{index}.rds"
    args = [design, method, str(size), str(seed), path]
    cmd = runner + ["worker.R", "time"] + args
    pid = os.posix_spawnp(cmd[0], cmd, os.environ)
    _, status, usage = os.wait4(pid, 0)
    if status or usage.ru_maxrss <= 0:
        raise RuntimeError(cmd)
    subprocess.run(runner + ["worker.R", "verify"] + args, check=True)
    with open(path + ".csv") as f:
        row, = list(csv.DictReader(f))
    unit = 1024**2 if sys.platform == "darwin" else 1024
    row.update(session=index, peak_mib=round(usage.ru_maxrss / unit, 3))
    return row


Path("measured").mkdir(exist_ok=True)
with open("results.csv", "x") as dest:
    index = 0
    for i, design in enumerate(["complete", "mixed", "blocks"]):
        for j, size in enumerate([1000, 10000]):
            for seed in range(901, 905):
                methods = ["labels", "sums"]
                if (seed + i + j) % 2 == 0:
                    methods.reverse()
                for method in methods:
                    index += 1
                    row = measure(design, method, size, seed, index)
                    if index == 1:
                        writer = csv.DictWriter(dest, list(row), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    dest.flush()
                    print(index, design, size, seed, method, row["p"], flush=True)
subprocess.run(runner + ["test-results.R", "results.csv"], check=True)
print("finished", flush=True)
