"""From the fastRI root, run python3 dev/release/check-signs.py (Python >= 3.9)."""
from fractions import Fraction
from math import ldexp, nextafter, inf
from pathlib import Path
import random
import struct
import subprocess
import tempfile


def terms(rng, case):
    # Start with exact cancellation across different denominators.
    n = rng.randint(1, 8)
    scores = [ldexp(rng.uniform(-1, 1), rng.randint(-1073, 1023)) for _ in range(n)]
    sizes = [rng.randint(2, 100) for _ in scores]
    weights = [rng.randint(-k, k) for k in sizes]
    rows = list(zip(scores, weights, sizes))
    rows.extend((x, -2 * w, 2 * d) for x, w, d in zip(scores, weights, sizes))

    # In two of every three cases perturb the sum or one stored input.
    if case % 3 == 1:
        rows.append((ldexp(1., rng.randint(-1074, 0)), rng.choice([-1, 1]), 3))
    if case % 3 == 2:
        rows[0] = (nextafter(scores[0], inf), weights[0], sizes[0])
    rng.shuffle(rows)
    return rows


if __name__ == "__main__":
    rng = random.Random(461)
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "signs.bin"
        # Binary transfer preserves each score. With decimal text, R
        # and Python can store different numbers for the same input.
        with path.open("wb") as out:
            for case in range(1200):
                rows = terms(rng, case)
                value = sum(Fraction(x) * w / d for x, w, d in rows)
                expected = int(value > 0) - int(value < 0)
                for x, w, d in rows:
                    out.write(struct.pack("<5d", case, x, w, d, expected))
        subprocess.run(["Rscript", "--vanilla", "dev/release/check-signs.R", path], check=True)
