"""Rational cross-checks for the four-label example in Section 6. Python 3.10+."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")


def grid(a):
    x = [-1, -a, 0, a, 1]
    d, q = a/(1+a), (1-a)/(1+a)
    top = [1, 0, d, 2*d, 1]
    mid = [2*d, a, d, a, 0]
    f = [top[::-1], mid[::-1], [d]*5, mid, top]
    for i in range(5):
        for j in range(5):
            assert f[i][j] == f[j][4-i]
            assert 0 <= f[i][j] <= 1
            assert (1-a)*f[i][j] <= abs(x[j]-1)+abs(x[i]-a)
        for l, r in combinations(range(5), 2):
            for k in range(l+1, r):
                assert ((x[r]-x[k])*f[i][l]+(x[k]-x[l])*f[i][r]
                        >= q*f[i][k]*(x[r]-x[l]))
    assert f[2][2] == d and f[3][4] == 0


def rotate(x, y, k):
    for _ in range(k):
        x, y = -y, x
    return x, y


def check(h, n):
    q = (1-h)/(1+h)
    a = h*(1-q**(n-2))
    hit = defaultdict(F)
    alive = {(F(0), F(0)): F(1)}
    for turn in range(1, n+1):
        nxt = defaultdict(F)
        for (x, y), weight in alive.items():
            if turn == 1:
                sons = [(0, h, F(1, 2)), (0, -h, F(1, 2))]
            elif turn == 2:
                s = y/h
                sons = [(s, y, h/(1+h)), (-s*h, y, 1/(1+h))]
            else:
                k = next(k for k in range(4) if rotate(-h, h, k) == (x, y))
                sons = []
                for t, p in ([(1, 1-q), (-h, q)] if turn < n else
                             [(1, (1+h)/2), (-1, (1-h)/2)]):
                    sons.append((*rotate(-h, t, k), p))
            assert sum(w for _, _, w in sons) == 1
            assert sum(w*i for i, _, w in sons) == x
            assert sum(w*j for _, j, w in sons) == y
            assert all(i == x for i, _, _ in sons) or all(j == y for _, j, _ in sons)
            for i, j, w in sons:
                assert w >= 0
                if max(abs(i), abs(j)) == 1:
                    for k in range(4):
                        hit[rotate(i, j, k)] += weight*w/4
                else:
                    nxt[i, j] += weight*w
        alive = nxt
    assert not alive and sum(hit.values()) == 1
    for axis in range(4):
        w0, w1 = (hit[rotate(1, t, axis)] for t in (-h, h))
        assert w0+w1 == F(1, 4)
        assert h*(w1-w0) == a/4
    assert sum(w*x*y for (x, y), w in hit.items()) == 0
    grid(a)


if __name__ == "__main__":
    params = sorted({F(i, k) for k in range(2, 12) for i in range(1, k)})
    turns = range(3, 21)
    for h in params:
        for n in turns:
            check(h, n)
    print(len(params)*len(turns), "exact grid and protocol checks passed")
