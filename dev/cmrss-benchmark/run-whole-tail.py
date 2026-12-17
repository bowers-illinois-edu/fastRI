"""Compare CMRSS calculations in fresh R processes."""
import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


scripts = Path("dev/cmrss-benchmark")


def prepare(folder, comparison):
    for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    libraries = {"whole-tail": "WHOLE_TAIL_LIB"}
    if comparison != "whole-tail":
        libraries["joint-observed"] = "JOINT_OBSERVED_LIB"
    for name, key in libraries.items():
        shutil.copy(scripts / f"{name}.cpp", folder)
        subprocess.run(["R", "CMD", "SHLIB", f"{name}.cpp"], cwd=folder, check=True)
        os.environ[key] = str(folder / f"{name}.so")
    tests = list(libraries)
    if comparison in ("treated-order", "cmrss-sampler"):
        tests.append("treated-order")
    if comparison == "cmrss-sampler":
        tests.append("cmrss-sampler")
    for name in (*tests, "shared-ranks", "endpoints", "public"):
        print("Testing", name, flush=True)
        subprocess.run(["Rscript", "--vanilla", scripts / f"test-{name}.R"], check=True)


def run(folder, seed, label):
    engine = {"current-cmrss": "native", "revised-cmrss": "cmrss"}.get(label, "direct")
    args = ["Rscript", "--vanilla", str(scripts / "public-worker.R"),
            engine, str(seed), str(folder), label]
    pid = os.posix_spawnp(args[0], args, os.environ)
    _, status, usage = os.wait4(pid, 0)
    if status != 0 or usage.ru_maxrss <= 0:
        raise RuntimeError(f"Failed to measure {seed} {label}")
    # As in run-combined.py, include startup and saving the results.
    peak = usage.ru_maxrss / (1024**2 if sys.platform == "darwin" else 1024)
    stem = folder / f"{seed}-{label}"
    with stem.with_suffix(".csv").open() as handle:
        row, = csv.DictReader(handle)
    row["peak_mib"] = round(peak, 3)
    return row, stem.with_suffix(".rds").read_bytes()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("machine", choices=("koelsch", "laptop"))
    parser.add_argument("--saved", type=Path, help="Earlier native or direct-sum RDS directory")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--joint", action="store_true",
                       help="Hold the C++ search fixed and compare the observed sums")
    modes.add_argument("--order", action="store_true",
                       help="Hold the joint sums fixed and reuse the treated order")
    modes.add_argument("--cmrss", action="store_true",
                       help="Keep CMRSS draws and compare all five changes together")
    args = parser.parse_args()
    if args.cmrss:
        comparison, pair = "cmrss-sampler", ["current-cmrss", "revised-cmrss"]
    elif args.order:
        comparison, pair = "treated-order", ["repeat-sort", "reuse-order"]
    elif args.joint:
        comparison, pair = "joint-observed", ["separate-sums", "joint-sums"]
    else:
        comparison, pair = "whole-tail", ["r-tail", "cpp-tail"]
    folder = Path(tempfile.mkdtemp(prefix=f"{comparison}-runs-")).resolve()
    print(folder, flush=True)
    prepare(folder, comparison)
    rows = []
    for seed in (601, 602, 603):
        # Alternate which method runs first. Each process starts with
        # the same data and draws from the same seed as its counterpart.
        labels = reversed(pair) if seed == 602 else pair
        reference = None
        if args.saved:
            original = "native" if args.cmrss else "direct"
            reference = (args.saved / f"{seed}-{original}.rds").read_bytes()
        for label in labels:
            row, saved = run(folder, seed, label)
            # Only the revised CMRSS worker saves the one-sided p-values.
            # Check that pair field by field after both processes exit.
            if label != "revised-cmrss":
                if reference is not None and saved != reference:
                    raise ValueError(f"Different test, limits, side p-values or RNG for {seed} {label}")
                reference = saved
            rows.append(row)
        if args.cmrss:
            subprocess.run(["Rscript", "--vanilla", scripts / "verify-cmrss-sampler.R",
                            folder, str(seed)], check=True)
        print("Matched", seed, flush=True)
    with (folder / f"{comparison}-{args.machine}.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
