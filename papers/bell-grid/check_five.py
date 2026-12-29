"""Exact checks of the nine-turn sign calculation. Python 3.10 or newer."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O.")

DATA = """
8 4 ++ bb 1/3 1/3
16 1 ++ -- 1/2 3/4
32 2 +- -+ 1 3/4
64 3 +- -b 3/4 1
33 2 ++ -- 1 1/4
66 3 +b -- 3/4 0
17 2 ++ +- 1/4 1/4
34 3 +- -- 3/4 3/4
68 1 +- -+ 1/2 1/4
136 4 ++ -- 1/4 1/4
137 4 ++ -- 1/4 1/4
69 1 ++ -- 1/2 3/4
138 4 ++ -- 1/4 1/4
139 4 ++ -- 1/4 1/4
35 1 a+ -- 2/3 3/4
70 4 +- -+ 1/4 3/4
140 1 +- -+ 3/4 0
281 3 +- -b 3/4 1
141 1 ++ -- 3/4 1
282 3 +b -- 3/4 0
71 4 +a -- 1/4 1/3
142 3 +b -- 3/4 0
285 4 +- -+ 1 1/4
143 3 +- -b 3/4 1
"""
T = {}
for line in DATA.strip().splitlines():
    k, i, x, y, p, q = line.split()
    assert int(k) not in T
    T[int(k)] = int(i) - 1, x, y, (Q(p), Q(q))

MARK = {133: 0, 277: 0, 278: 0, 272: 5, 275: 5, 128: 6,
        286: 6, 565: 10, 570: 10, 562: 15}
# Rows in the basis (1, sqrt(2), sqrt(6)).
EXPECTED = {0: (0, Q(3, 256), Q(1, 256)),
            5: (0, Q(1, 256), Q(3, 256)),
            6: (0, Q(1, 32), Q(1, 32)),
            10: (Q(1, 192), Q(3, 128), 0),
            15: (0, Q(3, 128), 0)}
total = {b: [Q(0)] * 3 for b in EXPECTED}
visited, leaves = set(), set()
hits = 0


def sign_pair(pair, sign):
    return tuple(Q("-b0a+".index(c) - 2, 2) * sign for c in pair)


def add_weight(word, square):
    for j, d in enumerate((1, 2, 6)):
        x = square / d
        root = Q(isqrt(x.numerator), isqrt(x.denominator))
        if root**2 == x:
            total[word][j] += root / 2
            return
    raise AssertionError(square)


def visit(k, signs, polar, masses):
    global hits
    if k not in T:
        leaves.add(k)
        if k not in MARK:
            return
        assert all(abs(x) == 1 for row in polar for x in row)
        word = sum((a != b) << i for i, (a, b) in enumerate(polar))
        assert word == MARK[k]
        assert prod(a for a, _ in polar) == (-1 if word == 15 else 1)
        square = prod(x for row in masses for x in row)
        assert square > 0
        add_weight(word, square)
        hits += 1
        return
    visited.add(k)
    i, left, right, p = T[k]
    assert k.bit_length() <= 9 and 0 <= i < 4
    x, y = sign_pair(left, signs[i]), sign_pair(right, signs[i])
    for j in (0, 1):
        assert 0 <= p[j] <= 1
        assert p[j]*x[j] + (1-p[j])*y[j] == polar[i][j]
    for side, child in enumerate((x, y)):
        next_polar, next_masses = polar.copy(), masses.copy()
        next_polar[i] = child
        next_masses[i] = tuple(
            masses[i][j] * (1-p[j] if side else p[j]) for j in (0, 1))
        visit(2*k + side, signs, next_polar, next_masses)


for choices in product((-1, 1), repeat=3):
    signs = choices + (prod(choices),)
    assert prod(signs) == 1
    init = [sign_pair(code, s) for code, s in zip(("0a", "+b", "a-", "00"), signs)]
    visit(8, signs, init, [(Q(1, 2),)*2]*3 + [(Q(1), Q(1))])

assert visited == set(T) and set(MARK) <= leaves and hits == 80
assert {k: tuple(t) for k, t in total.items()} == EXPECTED

scale = 10**16
roots = [Q(isqrt(d*scale**2), scale) for d in (1, 2, 6)]


def bounds(row):
    return (sum(q*r for q, r in zip(row, roots)),
            sum(q*(r+Q(1, scale)) for q, r in zip(row, roots)))


lo, hi = zip(*(bounds(total[b]) for b in (0, 5, 6, 10, 15)))
assert min(lo[1:]) > hi[0]
assert Q("0.25261068") < sum(lo) < sum(hi) < Q("0.25261069")
assert Q("0.22646955") < sum(lo[1:]) < sum(hi[1:]) < Q("0.22646956")
print("PASS: 8 prefixes, 80 marks, 5 exact radical sums.")
print("Relaxed weight in (0.25261068, 0.25261069).")
print("Crediting at most four rows gives < 0.22646956.")
