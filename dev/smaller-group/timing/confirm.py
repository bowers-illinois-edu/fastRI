"""Repeat the large study or compare the fastRI builds on matched pairs."""
import csv
import os
import sys
from pathlib import Path
import tempfile

from run import measure

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

if sys.argv[1:] == ["pairs"]:
    # Four seeds put each build first twice. Neither uses the changed branch.
    design, name = "pairs", "pairs.csv"
    methods = ["current", "smaller"]
    seeds = range(901, 905)
else:
    design, name = "other", "confirm.csv"
    methods = ["current", "smaller", "libcoin"]
    seeds = (902, 903)

with tempfile.TemporaryDirectory() as tmp, open(name, "x") as log:
    writer = None
    for draws in (1000, 10000):
        for seed in seeds:
            start = (seed - 901 + int(draws == 10000)) % len(methods)
            for method in methods[start:] + methods[:start]:
                row = measure(Path(tmp) / "trial", method, design, 100000,
                              draws, seed, "test")
                if writer is None:
                    writer = csv.DictWriter(log, list(row), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                log.flush()
                print(draws, seed, method, row["elapsed"], flush=True)
print("finished confirmations", flush=True)
