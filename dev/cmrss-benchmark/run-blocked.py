"""Run blocked CMRSS comparisons serially, alternating which sampler goes first."""
import argparse
import csv
import os
from pathlib import Path
import sys
import tempfile

scripts = Path("dev/cmrss-benchmark")


def measure(design, scores, sampler, seed, output):
    args = ["Rscript", "--vanilla", str(scripts / "blocked-worker.R"),
            design, scores, sampler, str(seed), str(output)]
    pid = os.posix_spawnp(args[0], args, os.environ)
    _, status, usage = os.wait4(pid, 0)
    if status != 0 or usage.ru_maxrss <= 0:
        raise RuntimeError(f"Failed to measure {args}")
    with output.open() as handle:
        row, = csv.DictReader(handle)
    # Peak resident memory includes R startup and loading both packages.
    scale = 1024**2 if sys.platform == "darwin" else 1024
    row["peak_mib"] = round(usage.ru_maxrss / scale, 3)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seeds", type=int, nargs="+", default=[601, 602, 603, 604])
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--paired", action="store_true",
                       help="Time direct CMRSS and fastRI back to back for polynomial method 1.")
    modes.add_argument("--native", action="store_true",
                        help="Time unmodified CMRSS separately.")
    args = parser.parse_args()
    for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

    with tempfile.TemporaryDirectory() as folder, args.output.open("x") as handle:
        writer = None
        for i, seed in enumerate(args.seeds):
            for design in ("pairs", "mixed", "larger"):
                fast = "cpp" if design == "larger" else "cpp_pairs"
                engines = [fast, "CMRSS"] if i % 2 else ["CMRSS", fast]
                if args.native:
                    engines = ["native"]
                score_sets = ("polynomial1", "polynomial2", "stephenson1")
                if args.paired:
                    engines = [fast, "native"] if i % 2 else ["native", fast]
                    score_sets = ("polynomial1",)
                for scores in score_sets:
                    for engine in engines:
                        row = measure(design, scores, engine, seed, Path(folder) / "run.csv")
                        if writer is None:
                            writer = csv.DictWriter(handle, fieldnames=list(row))
                            writer.writeheader()
                        writer.writerow(row)
                        handle.flush()
                        print(seed, design, scores, engine, row["elapsed"], flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
