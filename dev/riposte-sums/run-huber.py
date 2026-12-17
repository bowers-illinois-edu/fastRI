"""Run Huber, joint or quadratic comparisons on macOS or Linux. See README.md."""
import csv
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

command = ["Rscript", "--vanilla", "dev/riposte-sums/huber-timing.R"]


def measure(engine, n, kind, draws, seed, eval_batch=None):
    with tempfile.TemporaryDirectory() as directory:
        args = command + [engine, str(n), kind, str(draws), str(seed), directory]
        if eval_batch is not None:
            args.append(eval_batch)
        pid = os.posix_spawnp(args[0], args, os.environ)
        _, status, usage = os.wait4(pid, 0)
        if status:
            raise RuntimeError(f"Failed R run: {args}")
        # As in run-combined.py, peak RSS includes the whole R session.
        peak = usage.ru_maxrss / (1024**2 if sys.platform == "darwin" else 1024)
        with (Path(directory) / "times.csv").open() as handle:
            row = next(csv.DictReader(handle))
        digest = hashlib.sha256()
        with (Path(directory) / "check.rds").open("rb") as handle:
            for chunk in iter(lambda: handle.read(1048576), b""):
                digest.update(chunk)
        row.update(peak_mib=round(peak, 3), sha256=digest.hexdigest())
        return row


def compare_batches():
    # Match all assignments to the earlier Koelsch runs. Measure the
    # all-at-once version anew with each seed for the timing comparison.
    with Path("dev/riposte-sums/quadratic-cpp-koelsch.csv").open() as handle:
        reference = {(r["kind"], int(r["B"]), int(r["seed"])): r["sha256"]
                     for r in csv.DictReader(handle)
                     if r["engine"] == "both" and r["n"] == "5000"}
    writer = None
    for draws in (10000, 1000):
        limits = ["all", "128", "512"]
        if draws == 10000:
            limits.append("2048")
        position = 0
        for kind in ("digits15", "places2"):
            for seed in (901, 902, 903):
                # Rotate the first version across successive sets of runs.
                for limit in limits[position:] + limits[:position]:
                    row = measure("both", 5000, kind, draws, seed, limit)
                    if row["sha256"] != reference[kind, draws, seed]:
                        raise ValueError(f"Result differs from earlier Koelsch run: {row}")
                    if writer is None:
                        writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    sys.stdout.flush()
                    print(draws, kind, seed, limit, file=sys.stderr)
                position = (position + 1) % len(limits)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepared", action="store_true")
    study = parser.add_mutually_exclusive_group()
    study.add_argument("--large", action="store_true")
    study.add_argument("--joint", action="store_true")
    study.add_argument("--quadratic", action="store_true")
    study.add_argument("--batches", action="store_true")
    args = parser.parse_args()
    if args.quadratic or args.batches:
        # Regenerating normal draws on Linux changed some last digits.
        # Check before running any worker or replacing a saved input.
        if not args.prepared:
            parser.error("Use --prepared and the frozen outcomes in README.md")
        data = Path(os.environ["HUBER_WORK"]) / "outcomes.rds"
        expected = "d4e601c1759ab06e9aa852b6c4038eee2bb740654faaa6bf3397d683e65776d8"
        if not data.is_file() or hashlib.sha256(data.read_bytes()).hexdigest() != expected:
            parser.error("Use the frozen outcomes.rds described in README.md")
    for name in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"
    writer = None
    if args.joint or args.quadratic or args.batches:
        command[-1] = "dev/riposte-sums/joint-timing.R"
        if not args.prepared:
            subprocess.run(command + ["inputs"], check=True)
    if args.batches:
        compare_batches()
        return
    if args.quadratic:
        # Rotate the order so each version runs first six times.
        position = 0
        with Path("dev/riposte-sums/joint-laptop.csv").open() as handle:
            reference = {(int(r["n"]), r["kind"], int(r["B"]), int(r["seed"])): r["sha256"]
                         for r in csv.DictReader(handle) if r["engine"] == "joint"}
    # For the large study, time only the block calculation. Avoid
    # allocating the projected 1.68 GiB matrix and temporary copies.
    for n in ([100000] if args.large else [500, 5000]):
        for kind in (["digits15"] if args.large else ["digits15", "places2"]):
            if not args.prepared and not (args.joint or args.quadratic):
                subprocess.run(command + ["inputs", str(n), kind], check=True)
            for draws in (1000, 10000):
                for seed in ([901] if args.large else [901, 902, 903]):
                    engines = ["block"] if args.large else ["block", "global"]
                    if args.joint:
                        engines = ["joint", "replay"]
                    if args.quadratic:
                        versions = ["joint", "cov", "both", "eval"]
                        engines = versions[position:] + versions[:position]
                        position = (position + 1) % len(versions)
                    elif (seed + draws // 1000) % 2:
                        engines.reverse()
                    rows = [measure(e, n, kind, draws, seed) for e in engines]
                    if len({row["sha256"] for row in rows}) != 1:
                        raise ValueError(f"Different sums, p-values or RNG: {rows}")
                    if args.quadratic and rows[0]["sha256"] != reference[n, kind, draws, seed]:
                        raise ValueError("Results differ from the original joint run")
                    if writer is None:
                        writer = csv.DictWriter(sys.stdout, fieldnames=rows[0],
                                                lineterminator="\n")
                        writer.writeheader()
                    writer.writerows(rows)
                    sys.stdout.flush()
                    print(n, kind, draws, seed, file=sys.stderr)


if __name__ == "__main__":
    main()
