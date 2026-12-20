"""Exact grid cross-check for the four-outcome instrument. Standard Python 3."""
from fractions import Fraction as F


def failure(a, n):
    if n < 2:
        return F(1)
    if n == 2:
        return a / (1 + a)
    b = min(a, (1 - a) / 2)
    return b * ((1 - a) / (1 + a)) ** (n - 3) / (1 + a)


def check(a, horizon):
    knots = (-F(1), -a, F(0), a, F(1))
    points = [(x, y) for x in knots for y in knots]
    hits = {(1, a), (-a, 1), (-1, -a), (a, -1)}
    loss = {p: F(p not in hits) for p in points}

    def update(x, y):
        # All rows, all columns, all bracketing chords. No symmetry reduction.
        best = loss[x, y]
        for l in knots:
            for r in knots:
                if l < x < r:
                    best = min(best, ((r - x) * loss[l, y]
                                      + (x - l) * loss[r, y]) / (r - l))
                if l < y < r:
                    best = min(best, ((r - y) * loss[x, l]
                                      + (y - l) * loss[x, r]) / (r - l))
        return best

    for n in range(horizon + 1):
        q = (1 - a) / (1 + a)
        b = min(a, (1 - a) / 2)
        for (x, y), actual in loss.items():
            s, t = sorted((abs(x), abs(y)))
            if (x, y) in hits:
                expected = F(0)
            elif n == 0 or s == 1:
                expected = F(1)
            elif t == 1:
                expected = (a if s == 0 else 2 * a) / (1 + a)
            elif t == 0:
                expected = failure(a, n)
            elif s == 0:
                expected = F(1, 2) if n == 1 else b * q ** (n - 2) / (1 + a)
            else:
                expected = (1 - a) / 2 if n == 1 else b * q ** (n - 1)
            if actual != expected:
                raise ArithmeticError((a, n, x, y, actual, expected))
        if n < horizon:
            loss = {p: update(*p) for p in points}


if __name__ == "__main__":
    values = [F(k, 43) for k in range(1, 43)] + [F(1, 3)]
    for a in values:
        check(a, 18)
    print("PASS: 43 exact parameters, depths 0 through 18, 25 nodes.")
