"""Compare full and batched fastRI matrices using the same ri2 checkout."""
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

bench = Path("dev/ri2-benchmark")
print("design,draws,seed,size,seconds,upper_p,peak_MiB")
with tempfile.TemporaryDirectory() as folder:
    for design in ("complete", "blocked"):
        for draws in (1000, 10000):
            for seed in (701, 702, 703):
                batch = 333 if draws == 1000 else 1000
                sizes = [draws, batch]
                paths = {s: Path(folder) / f"{s}.rds" for s in sizes}
                if seed == 702:
                    sizes.reverse()
                for size in sizes:
                    cmd = ["Rscript", "--vanilla", bench / "trial.R", design,
                           str(draws), str(size), paths[size], str(seed)]
                    with tempfile.TemporaryFile() as log:
                        with subprocess.Popen(cmd, stdout=log) as child:
                            _, status, usage = os.wait4(child.pid, 0)
                            child.returncode = os.waitstatus_to_exitcode(status)
                            if child.returncode:
                                raise SystemExit(child.returncode)
                        log.seek(0)
                        print(log.read().decode(), usage.ru_maxrss / 2**20, sep=",", flush=True)
                subprocess.run(["Rscript", "--vanilla", bench / "check.R",
                                paths[draws], paths[batch]], check=True)
