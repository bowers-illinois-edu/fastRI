"""Run from the timing directory. Check complete results before reporting medians."""
import csv
import itertools
from collections import defaultdict
from pathlib import Path
from statistics import median


def key(row):
    return (int(row["n"]), row["design"], int(row["B"]), int(row["seed"]),
            row["task"], row["method"])


def expected_cases():
    for draws, seed, method in itertools.product((1000, 10000), range(901, 905),
                                                  ("current", "smaller")):
        yield 100000, "pairs", draws, seed, "test", method
    for n, draws in itertools.product((10000, 100000), (1000, 10000)):
        designs = ["mixed", "other"]
        if n == 10000:
            designs.extend(["complete", "pairs"])
        for design in designs:
            for task in ("assignments", "sums", "test"):
                methods = ["current", "smaller"]
                if task == "test":
                    methods.append("libcoin")
                repeat = n == 10000 or (task == "test" and design == "other")
                for seed in ([901, 902, 903] if repeat else [901]):
                    for method in methods:
                        yield n, design, draws, seed, task, method


def read_rows(machine):
    rows = {}
    for part in ("large", "repeat", "confirm", "pairs"):
        with open(f"{machine}-{part}.csv") as f:
            for row in csv.DictReader(f):
                k = key(row)
                assert k not in rows, k
                rows[k] = row
    assert set(rows) == set(expected_cases())
    for k, row in rows.items():
        n, design, draws, seed, task, method = k
        assert float(row["peak_mib"]) > 0 and float(row["elapsed"]) > 0
        if task == "test":
            assert 0 <= int(row["ties"]) <= int(row["hits"]) <= draws
            p = (1 + int(row["hits"])) / (1 + draws)
            assert abs(float(row["p"]) - p) < 1e-14
            base = rows[n, design, draws, seed, "test", "current"]
            assert row["observed"] == base["observed"]
        else:
            test = rows[n, design, draws, seed, "test", method]
            assert test["rng"] == row["rng"], k
            if task == "sums":
                assert test["sha256"] == row["sha256"], k
        if design == "pairs" and method == "smaller":
            assert rows[k[:-1] + ("current",)]["sha256"] == row["sha256"]
    return rows


def check_earlier(rows, machine):
    # With pairs, the earlier prototype became today's cpp_pairs option.
    checked = 0
    for size in (10000, 100000):
        path = Path("../../pair-benchmark") / f"{machine}-{size}.csv"
        with path.open() as f:
            for old in csv.DictReader(f):
                if old["method"] not in ("prototype", "libcoin"):
                    continue
                method = "current" if old["method"] == "prototype" else "libcoin"
                k = (size, old["design"], int(old["B"]), int(old["seed"]),
                     "test", method)
                if k in rows:
                    assert rows[k]["sha256"] == old["sha256"], k
                    checked += 1
    assert checked == 46
    print(machine, checked, "previous results reproduced")


def summarize():
    groups = defaultdict(list)
    laptop = read_rows("laptop")
    koelsch = read_rows("koelsch")
    for k in laptop:
        # Compare the Monte Carlo results and generator states, excluding
        # machine-specific performance and formatting of numeric p-values.
        for field in ("observed", "hits", "ties", "sha256", "rng"):
            assert laptop[k][field] == koelsch[k][field], (field, k)
    for machine, data in (("laptop", laptop), ("koelsch", koelsch)):
        check_earlier(data, machine)
        for (n, design, draws, seed, task, method), row in data.items():
            groups[machine, n, design, draws, task, method].append(row)
    print(len(laptop), "measurements per machine")
    with open("summary.csv", "w") as log:
        writer = csv.writer(log, lineterminator="\n")
        writer.writerow(["machine", "n", "design", "draws", "task", "method",
                         "runs", "median_s", "min_s", "max_s", "median_peak_mib",
                         "max_peak_mib"])
        for k, rows in sorted(groups.items()):
            seconds = [float(r["elapsed"]) for r in rows]
            rss = [float(r["peak_mib"]) for r in rows]
            stats = (median(seconds), min(seconds), max(seconds), median(rss), max(rss))
            writer.writerow([*k, len(rows), *(round(x, 3) for x in stats)])


if __name__ == "__main__":
    summarize()
