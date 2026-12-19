"""Independent 75-digit LR references from explicit finite distributions.
Run with Python 3.11 or later. No outside packages are required.
"""
from decimal import Decimal as D, getcontext
import csv
import sys

getcontext().prec = 75
pi = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
phi0 = 1 / (2 * pi).sqrt()


def upper(w):
    # Integrate the power series of the normal density near zero.
    assert abs(w) < D("0.2")
    term = w
    area = w
    for k in range(1, 26):
        term *= -w * w / (2 * k)
        area += term / (2 * k + 1)
    return D("0.5") - area * phi0


def reference(sums, t):
    theta = D(0)
    for step in range(20):
        weights = [(theta * x).exp() for x in sums]
        mean = sum(x * p for x, p in zip(sums, weights)) / sum(weights)
        var = sum(p * (x - mean)**2 for x, p in zip(sums, weights)) / sum(weights)
        if abs(mean - t) < D("1e-64"):
            break
        theta += (t - mean) / var
    assert abs(mean - t) < D("1e-64")
    k = (sum(weights) / len(sums)).ln()
    w = (2 * (theta * t - k)).sqrt().copy_sign(theta)
    u = theta * var.sqrt()
    p = upper(w) + phi0 * (-w * w / 2).exp() * (1 / u - 1 / w)
    assert 0 < p < 1
    return float(theta), float(p)


out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["design", "t", "theta", "p"])
for val in ("0.000002", "0.00001", "0.0001", "0.001", "0.003", "0.0099", "0.0101"):
    for sign in (-1, 1):
        t = D.from_float(sign * float(val))
        # The third example uses one treated person among three.
        # Use the exact numbers stored by R, even if their sum is nonzero.
        examples = {"pair": [-1, 1], "skew": [-1, -1, -1, 3],
                    "observed": [-1, t, D.from_float(1.0 - float(t))],
                    "mixed": [a + b for a in (-1, 1) for b in (-1, -1, -1, 3)]}
        for name, scores in examples.items():
            theta, prob = reference(list(map(D, scores)), t)
            out.writerow([name, float(t), theta, prob])
