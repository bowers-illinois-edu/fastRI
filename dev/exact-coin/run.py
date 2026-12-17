"""Run sequentially from dev/exact-coin. The two packages share no fitted objects."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

# As in dev/smaller-group/timing/run.py, wait4 reports the whole R process.
def child(design, mode, file, target):
    args = ["Rscript", "--vanilla", "worker.R", design, mode, str(file), target]
    pid = os.posix_spawnp(args[0], args, os.environ)
    _, status, usage = os.wait4(pid, 0)
    if status or usage.ru_maxrss <= 0:
        raise RuntimeError(args)
    scale = 1024**2 if sys.platform == "darwin" else 1024
    return round(usage.ru_maxrss / scale, 3)


def main(dest):
    dest.mkdir(exist_ok=False)
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"
    # Test again in exactly the environment used for timing. No measurements
    # start if either package disagrees with the independent probabilities.
    log = dest / "agreement.log"
    with log.open("w") as handle:
        subprocess.run(["Rscript", "--vanilla", "test-agreement.R"],
                       stdout=handle, stderr=subprocess.STDOUT, check=True)
    rows = [line.split() for line in log.read_text().splitlines()]
    targets = {r[0]: r[3] for r in rows if len(r) == 6 and r[1] == "greater"}
    designs = ["ranks_center", "ranks_cutoff", "ranks_rare", "binary",
               "pairs", "varying_pairs", "mixed"]
    if rows[-1] != ["finished"] or len(targets) != 27:
        raise RuntimeError("Agreement checks incomplete")
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "result.csv"
        with (dest / "times.csv").open("x") as handle:
            writer = None
            for design in designs:
                child(design, "time", path, targets[design])
                with path.open() as timings:
                    reader = csv.DictReader(timings)
                    if writer is None:
                        writer = csv.DictWriter(handle, reader.fieldnames, lineterminator="\n")
                        writer.writeheader()
                    writer.writerows(reader)
                handle.flush()
                print("timed", design, flush=True)
        with (dest / "peak.csv").open("x") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["trial", "design", "method", "peak_mib", "p"])
            for trial in (1, 2):
                for design in designs:
                    methods = ["baseline", "fastRI", "coin"]
                    if design in ("pairs", "varying_pairs"):
                        methods.append("paired")
                    if trial == 2:
                        methods.reverse()
                    for method in methods:
                        peak = child(design, method, path, targets[design])
                        writer.writerow([trial, design, method, peak, path.read_text().strip()])
                        handle.flush()
                    print("memory", trial, design, flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
