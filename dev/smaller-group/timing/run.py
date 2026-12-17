"""Run one measurement per child, sequentially. See dev/pair-benchmark/run.py."""
import csv
import hashlib
import os
from pathlib import Path
import sys
import tempfile


def measure(stem, method, design, n, draws, seed, task):
    args = ["Rscript", "--vanilla", "worker.R", method, design, str(n),
            str(draws), str(seed), str(stem), task]
    library = "smaller/lib" if method == "smaller" else "current"
    env = dict(os.environ, R_LIBS=str(Path(library).resolve()))
    pid = os.posix_spawnp(args[0], args, env)
    _, status, usage = os.wait4(pid, 0)
    if status or usage.ru_maxrss <= 0:
        raise RuntimeError(args)
    with stem.with_suffix(".csv").open() as handle:
        row, = csv.DictReader(handle)
    scale = 1024**2 if sys.platform == "darwin" else 1024
    row["peak_mib"] = round(usage.ru_maxrss / scale, 3)
    for key, suffix in (("sha256", ".rds"), ("rng", ".rng")):
        row[key] = hashlib.sha256(stem.with_suffix(suffix).read_bytes()).hexdigest()
    return row


def run_case(stem, n, design, draws, seed):
    rows = []
    for task in ("test", "sums", "assignments"):
        methods = ["current", "smaller"]
        if task == "test":
            methods.append("libcoin")
        start = (seed - 901 + int(draws == 10000)) % len(methods)
        for method in methods[start:] + methods[:start]:
            row = measure(stem, method, design, n, draws, seed, task)
            print(n, design, draws, seed, task, method, row["elapsed"], flush=True)
            rows.append(row)
    # Within a build every task uses the same random stream. Only the
    # two scoring tasks can be compared on all ordered statistics.
    for method in ("current", "smaller"):
        group = [row for row in rows if row["method"] == method]
        if len({row["rng"] for row in group}) != 1:
            raise ValueError("Different final random states")
        if group[0]["sha256"] != group[1]["sha256"]:
            raise ValueError("Different sums for the same seed")
    if design == "pairs" and len({r["sha256"] for r in rows
                                    if r["method"] != "libcoin" and r["task"] == "test"}) != 1:
        raise ValueError("Pair draws changed")
    return rows


def main(path, n, designs, seeds):
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"
    with tempfile.TemporaryDirectory() as tmp, open(path, "x") as log:
        writer = None
        for design in designs:
            for draws in (1000, 10000):
                for seed in seeds:
                    rows = run_case(Path(tmp) / "trial", n, design, draws, seed)
                    if writer is None:
                        writer = csv.DictWriter(log, list(rows[0]), lineterminator="\n")
                        writer.writeheader()
                    writer.writerows(rows)
                    log.flush()
    print("finished", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3].split(","),
         [int(s) for s in sys.argv[4:]] or [901, 902, 903])
