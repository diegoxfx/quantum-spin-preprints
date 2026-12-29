"""Exact checks for weak measurements and conditional gains. Python 3.10+."""
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions.")


def walk():
    count = 0
    for m in range(2, 90):
        e = [F(i*(m*m-i*i), 3*m) for i in range(m+1)]
        for i in range(1, m):
            assert e[i]-(e[i-1]+e[i+1])/2 == F(i, m)
            assert e[i]+e[m-i] == i*(m-i)
            assert e[i] <= F(i*m, 3)
            count += 1
    print(count, "states of the absorbing walk")


def transfer():
    count = 0
    grid = [F(j, 8) for j in range(-8, 9)]
    for d, x, t, delta in product(grid, grid, grid, (F(1, 100), F(1, 8), F(1, 4))):
        if d*d+x*x > 1:
            continue
        u = 2*delta/(1+2*delta)
        s = u/(1+u)
        det = 1-u*u*(d*d+x*x)
        assert s*(1+d)+(1-s)*(1-u*d) == 1 and s*x+(1-s)*(-u*x) == 0
        fallback = F(0)
        for v in (-1, 1):
            q = det/(2*(1-v*u*x))
            assert q <= min(1-u*d, 1+u*d)
            assert (1-u*d-q)*(1+u*d-q) == (v*q-u*x)**2
            fallback += (1+v*t)*q/4
        gain = s*((1-t*x)/4+delta)+(1-s)*fallback-F(1, 4)
        assert gain >= delta**2/(1+4*delta)
        if d == 0:
            assert gain == s*delta
        count += 1
    print(count, "transfer and complementary-filter tests")


def tree(k):
    # Full-rank tree before optional slowing by the walk in the paper.
    # The block effects are scalar on the data and specified by their crosses.
    e = F(1, k)
    lam = 1-e
    r = 1+e*e
    ratios = [(r, 1/r), (1/r, r)]*2
    signs = (-1, 1)
    count, total = 0, F(0)
    for u in product(signs, repeat=4):
        initial = [s*e/4 for s in u]
        child = [[c+(1-e)*v for v in signs] for c in initial]
        assert all((a+b)/2 == c and 0 < abs(c) < 1 and
                   0 < abs(a) < 1 and 0 < abs(b) < 1
                   for (a, b), c in zip(child, initial))
        for v in product(signs, repeat=4):
            if prod(v) != -1:
                continue
            # On both data coordinates test E-F^*F > 0.
            t = [(s*p, s*q) for s, (p, q) in zip(v, ratios)]
            for i in range(4):
                assert abs(t[i][0]) != abs(t[i][1])
                c = initial[i]+(1-e)*v[i]
                for d0 in t[i]:
                    a, b, off = 1-lam**2, 1-(lam*d0)**2, c-lam**2*d0
                    assert a > 0 and b > 0 and a*b > off**2

            # Actual two-row maps are lam B_i [I, diag(t_i)], B=(I,I,J,J).
            # Check the whole tensor, omitting the common 1/sqrt(8).
            J = ((0, 1), (-1, 0))
            a0, b0, c0, d0 = t
            s2 = F(0)
            for a, b, c, d in product((0, 1), repeat=4):
                raw = lam**4*(int(a == b and c == d) +
                              (-a0[a]*d0[a]*J[a][d])*(c0[b]*b0[b]*J[c][b]))
                assert raw == lam**4*int(a == c and b == d)
                s2 += raw*raw
            count += 1
            total += s2/(8*256)
    assert count == 128 and total == lam**8/4 < F(1, 4)
    print("k =", k, "strict rational records =", count,
          "physical weight =", float(total))


if __name__ == "__main__":
    walk()
    transfer()
    for n in (4, 8, 16, 32, 100, 10000, 1000000):
        tree(n)
