"""Independent small exact checks for Sections 2 and 5. Python 3, standard library."""
from fractions import Fraction as Q
from itertools import product
from math import prod

bits = (0, 1)
signs = (-1, 1)
data = list(product(bits, repeat=4))  # A, B, C, D


def matrix(z=0, x=0):
    return [[1 + z, x], [x, 1 - z]]


def check_sep(a, b):
    c = (1 - a*a) / (1 + a*a)
    d = (1 - b*b) / (1 + b*b)
    g = (1+c)*(1+d)
    assert g >= 2
    factors = [matrix(a), matrix(x=b), matrix(-a), matrix(x=-b)]
    states = [[v for v in data if v[0] == v[j] and v[2] == v[4-j]]
              for j in (1, 3)]

    def entry(i, j):
        return sum(prod(f[r][s] for f, r, s in zip(factors, left, right))
                   for left in states[i] for right in states[j]) * Q((-1)**(i+j), 4)

    assert entry(0, 0) == entry(1, 1) == 1
    cross = entry(0, 1)
    assert cross == entry(1, 0) == 2/g - 1
    w = 1/(1-cross)
    assert 0 <= w <= 1 and w*cross + (1-w) == 0
    assert (1+cross)*w == 1/(g-1)

def check_local(t):
    alpha, beta = 1/(1+2*t), t/(1+2*t)
    assert alpha + 2*beta == 1
    total = 0
    for j, k, s, r, delta, zeta in product(bits, bits, signs, signs, signs, signs):
        # Undo the initial symmetry change on the two matching amplitudes.
        eps = delta*zeta
        for a, b, c, d in data:
            aa, cc = a ^ j, c ^ k
            y0 = (aa == b ^ j) * (cc == d ^ k)
            # The two phase corrections are on the neighbors' flag-one inputs.
            y1 = ((s*r) * (s*r) * delta*zeta * (aa == 1 ^ d ^ j) *
                  (cc == 1 ^ b ^ k) * (-eps)**(a+c))
            assert y0 + y1 == (a == c)*(b == d)*eps**(a+b)
            total += (y0+y1)**2 * (alpha, beta)[a] * (alpha, beta)[c] / 128
    assert total == (1+t*t)/(1+2*t)**2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    checked = 0
    for a, b in product([Q(i, 12) for i in range(13)], repeat=2):
        if (1+a*a)*(1+b*b) <= 2:
            check_sep(a, b)
            checked += 1
    for i in range(33):
        check_local(Q(i, 32))
    print(checked, "separable cases and 33 x 64 local records checked")
