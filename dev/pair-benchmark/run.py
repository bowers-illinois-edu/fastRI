"""Time the same upper-tail test in fresh, sequential R processes."""
import csv
import hashlib
import os
from pathlib import Path
import sys
import tempfile


def measure(directory, method, design, n, draws, seed):
    stem = directory / "trial"
    args = ["Rscript", "--vanilla", "dev/pair-benchmark/worker.R",
            method, design, str(n), str(draws), str(seed), str(stem)]
    pid = os.posix_spawnp(args[0], args, os.environ)
    _, status, usage = os.wait4(pid, 0)
    if status or usage.ru_maxrss <= 0:
        raise RuntimeError(args)
    with stem.with_suffix(".csv").open() as handle:
        row, = csv.DictReader(handle)
    # macOS reports bytes, Linux reports KiB. This includes R startup.
    scale = 1024**2 if sys.platform == "darwin" else 1024
    row["peak_mib"] = round(usage.ru_maxrss / scale, 3)
    data = stem.with_suffix(".rds").read_bytes()
    row["sha256"] = hashlib.sha256(data).hexdigest()
    return row, data


def main(path, n, seeds):
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"
    with tempfile.TemporaryDirectory() as tmp, open(path, "x") as log:
        writer = None
        methods = ["current", "prototype", "libcoin"]
        for draws in (1000, 10000):
            for design in ("pairs", "mixed", "other"):
                for i, seed in enumerate(seeds):
                    # Rotate the method that starts each comparison.
                    records = {}
                    for method in methods[i:] + methods[:i]:
                        row, data = measure(Path(tmp), method, design, n, draws, seed)
                        if writer is None:
                            writer = csv.DictWriter(log, list(row), lineterminator="\n")
                            writer.writeheader()
                        writer.writerow(row)
                        log.flush()
                        records[method] = data
                        print(design, draws, seed, method, row["elapsed"], flush=True)
                    if design == "other" and records["prototype"] != records["current"]:
                        raise ValueError("Changed sums or RNG state without pairs")
    print("finished", flush=True)


if __name__ == "__main__":
    seeds = [int(s) for s in sys.argv[3:]] or [901, 902, 903]
    main(sys.argv[1], int(sys.argv[2]), seeds)
