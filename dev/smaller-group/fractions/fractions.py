"""Apply the existing full-test benchmark to three complete allocations."""
import csv
from itertools import permutations
import os
from pathlib import Path

from run import measure

# Each fraction and each method appears first, second and last twice.
# Change the order of the fractions between the short and long tests.
allocations = list(permutations((1000, 5000, 9000)))
methods = list(permutations(("cpp", "cpp_smaller", "libcoin")))
assert len(set(allocations)) == len(set(methods)) == 6
Path("draws").mkdir()
with open("times.csv", "x") as log:
    writer = None
    for i, seed in enumerate(range(901, 907)):
        for b, draws in enumerate((1000, 10000)):
            for treated in allocations[(i + 3 * b) % 6]:
                os.environ["TREATED"] = str(treated)
                order = methods[(i + treated // 1000 + b) % 6]
                for method in order:
                    # Preserve each ordered vector to verify complementary sums.
                    stem = Path("draws") / f"{treated}-{draws}-{seed}-{method}"
                    row = measure(stem, method, "complete", 10000, draws, seed, "test")
                    row["treated"] = treated
                    if writer is None:
                        writer = csv.DictWriter(log, list(row), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    log.flush()
                    print(seed, draws, treated, method, row["elapsed"], flush=True)
print("finished all fractions", flush=True)
