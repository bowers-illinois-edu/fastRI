"""Run each calculation in a fresh R process on macOS or Linux."""
import csv
import hashlib
import os
from pathlib import Path
import sys
import tempfile


def run(package, engine, draws, seed):
    with tempfile.TemporaryDirectory() as directory:
        args = ["Rscript", "--vanilla", "dev/batch-benchmark/combined.R",
                package, engine, str(draws), str(seed), directory]
        pid = os.posix_spawnp(args[0], args, os.environ)
        _, status, usage = os.wait4(pid, 0)
        if status != 0:
            raise RuntimeError(f"R process failed for {args}")
        # wait4 reports the peak RSS of this child, in bytes on macOS
        # and KiB on Linux. Include startup, warmup and output.
        peak = usage.ru_maxrss / (1024**2 if sys.platform == "darwin" else 1024)
        with (Path(directory) / "times.csv").open() as handle:
            rows = list(csv.DictReader(handle))
        saved = (Path(directory) / "check.rds").read_bytes()
        digest = hashlib.sha256(saved).hexdigest()
        for row in rows:
            row.update(peak_mib=round(peak, 3), sha256=digest)
        return rows, saved


def main():
    for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    writer = None
    for seed in (901, 902, 903):
        for draws in (1000, 10000):
            for package in ("CMRSS", "riposte"):
                engines = ["matrix", "direct"]
                if (seed + draws // 1000) % 2:
                    engines.reverse()
                first, reference = run(package, engines[0], draws, seed)
                second, candidate = run(package, engines[1], draws, seed)
                if candidate != reference:
                    raise ValueError(f"Different sums, RNG or p-values: {package} {draws} {seed}")
                if writer is None:
                    writer = csv.DictWriter(sys.stdout, fieldnames=list(first[0]),
                                            lineterminator="\n")
                    writer.writeheader()
                writer.writerows(first + second)
                sys.stdout.flush()
                print(package, draws, seed, file=sys.stderr)


if __name__ == "__main__":
    main()
