"""Measure full upper-tail tests after installing the public option."""
import csv
from itertools import permutations
import os
from pathlib import Path

from run import measure

# Keep the six original allocations in the same relative order.
counts = (4000, 5500, 4800, 6000, 4500, 5200)
orders = list(permutations(("cpp_auto", "cpp_smaller", "libcoin")))
Path("draws").mkdir()
with open("times.csv", "x") as log:
    writer = None
    for i, seed in enumerate(range(901, 907)):
        for b, draws in enumerate((1000, 10000)):
            start = (i + 3 * b) % len(counts)
            for treated in counts[start:] + counts[:start] + (5000, 5280):
                design = "other" if treated == 5280 else "complete"
                os.environ["TREATED"] = str(treated)
                position = (counts + (5000, 5280)).index(treated)
                for method in orders[(i + position + b) % 6]:
                    stem = Path("draws") / f"{treated}-{draws}-{seed}-{method}"
                    row = measure(stem, method, design, 10000, draws, seed, "test")
                    row["treated"] = treated
                    if writer is None:
                        writer = csv.DictWriter(log, list(row), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    log.flush()
                    print(seed, draws, treated, method, row["elapsed"], flush=True)
