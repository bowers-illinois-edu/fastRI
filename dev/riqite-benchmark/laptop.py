"""Run from the fastRI root on macOS with RIQITE 1.0.2 on R's library path."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

if sys.platform != "darwin":
    raise SystemExit("This script reads macOS maximum resident memory in bytes.")
for variable in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

bench = Path("dev/riqite-benchmark")
subprocess.run(["Rscript", "--vanilla", bench / "test.R"], check=True)
methods = ["native", "split", "fastperm"]
writer = None
with tempfile.TemporaryDirectory() as folder:
    # The child reports analysis time. The parent measures the whole
    # process, including loading packages and computing the checksums.
    os.environ["RIQITE_RUN_DIR"] = folder
    for draws in ("1000", "10000"):
        for index, seed in enumerate(("701", "702", "703")):
            # Rotate the order so each method runs first once.
            for method in methods[index:] + methods[:index]:
                args = [method, draws, seed]
                with subprocess.Popen(["Rscript", "--vanilla", bench / "worker.R",
                                       *args], stdout=sys.stderr) as child:
                    _, status, usage = os.wait4(child.pid, 0)
                    child.returncode = os.waitstatus_to_exitcode(status)
                    if child.returncode:
                        raise SystemExit(child.returncode)
                with (Path(folder) / ("-".join(args) + ".csv")).open() as handle:
                    row, = csv.DictReader(handle)
                row["peak"] = usage.ru_maxrss / 2**20
                if writer is None:
                    writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                sys.stdout.flush()
