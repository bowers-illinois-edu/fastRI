"""One fresh process per timing, plus a separate process for verification."""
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

builds = ["baseline", "greedy", "planned"]
designs = ["57_2", "100_10", "100_90", "820_4", "820_816", "4096_2",
           "4000_100", "4000_101", "10000_2", "10000_10", "mixed"]
if os.environ.get("FASTRI_HOST") not in ("laptop", "koelsch"):
    raise RuntimeError("Specify FASTRI_HOST=laptop or FASTRI_HOST=koelsch")
runner = ["Rscript", "--vanilla", "worker.R"]


def run(design, build, size, seed, task, index):
    os.environ["R_LIBS"] = str(Path("..", build).resolve())
    path = f"measured/{index}.rds"
    args = [design, build, str(size), str(seed), task, path]
    cmd = runner + ["measure"] + args
    pid = os.posix_spawnp(cmd[0], cmd, os.environ)
    _, status, usage = os.wait4(pid, 0)
    if status or usage.ru_maxrss <= 0:
        raise RuntimeError(cmd)
    subprocess.run(runner + ["verify"] + args, check=True)
    with open(path + ".csv") as f:
        row, = list(csv.DictReader(f))
    unit = 1024**2 if sys.platform == "darwin" else 1024
    row.update(session=index, peak_mib=round(usage.ru_maxrss / unit, 3))
    return row


# Allow a restart after interruption without deleting existing timings.
Path("measured").mkdir(exist_ok=True)
out = Path("results.csv")
done = []
if out.exists():
    with out.open() as f:
        done = list(csv.DictReader(f))
with out.open("a") as dest:
    writer = None
    index = 0
    for i, design in enumerate(designs):
        for j, size in enumerate([1000, 10000]):
            for k, task in enumerate(["labels", "test"]):
                for seed in range(901, 904):
                    start = (i + j + k + seed - 901) % 3
                    for build in builds[start:] + builds[:start]:
                        index += 1
                        if index <= len(done):
                            old = done[index - 1]
                            if [old[t] for t in ("design", "build", "B", "seed", "task")] != [
                                    design, build, str(size), str(seed), task]:
                                raise RuntimeError("Start in a clean directory")
                            continue
                        row = run(design, build, size, seed, task, index)
                        if writer is None:
                            writer = csv.DictWriter(dest, list(row), lineterminator="\n")
                            if not done:
                                writer.writeheader()
                        writer.writerow(row)
                        dest.flush()
                        print(index, design, size, task, build, seed, flush=True)
subprocess.run(["Rscript", "--vanilla", "test-results.R", "results.csv"], check=True)
print("finished", flush=True)
