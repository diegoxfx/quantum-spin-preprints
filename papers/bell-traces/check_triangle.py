"""Constant checks for the single qubit support price. Python 3.10+."""
from math import isqrt
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

S = 1 << 100


def ceil_div(a, b):
    return -((-a)//b)


class I:
    """Closed interval with endpoints on the grid 2^-100."""
    def __init__(self, low, high):
        assert low <= high
        self.lo, self.hi = low, high

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        y = box(y)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        y = box(y)
        m = (self.lo*y.lo, self.hi*y.lo, self.lo*y.hi, self.hi*y.hi)
        return I(min(m)//S, ceil_div(max(m), S))

    __rmul__ = __mul__

    def inverse(self):
        assert self.lo > 0
        return I(S*S//self.hi, ceil_div(S*S, self.lo))

    def __truediv__(self, y):
        return self*box(y).inverse()

    def __rtruediv__(self, y):
        return self.inverse()*y


def box(a):
    if isinstance(a, I):
        return a
    n, d = a.numerator, a.denominator
    return I(n*S//d, ceil_div(n*S, d))


def root(a):
    a = box(a)
    assert a.lo >= 0
    return I(isqrt(a.lo*S), isqrt(a.hi*S)+1)


K, L = box(F(221, 100)), box(F(183, 100))
u, v = box(F(11, 10)), root(L-1)
rt = root(2)
a = 6+4*u*root((4*(L-1)-1)/(L+1))
A = 6*root(K*L)-2*u*root(L)
alpha, beta = (root(K)-u)*root(L), root(K)*(root(L)-v)
B = (A+a/rt)/2
g = 2*u*(root(L)-v)
p = A/(4*B)


def positive(x):
    assert x.lo > 0


def main():
    positive(1-g)
    positive(root(K/L)-g-F(1, 8))
    positive(A-8)
    positive(B-4*alpha-3*beta-4/rt-1)
    positive(B-4*alpha-3*beta/2-2/rt-a*(rt-1)/2-1)
    positive((a-8)/rt-6*beta+F(13, 5))
    positive(F(13, 5)-(a-6)/rt+6*beta/rt)
    positive(2*rt-F(13, 5))
    positive(p-F(2814324235, 10**10))
    positive(F(2814324236, 10**10)-p)
    positive((F(29, 100)-p)/(1-p)-F(119, 10000))
    print("All constant comparisons hold; 0.2814324235 < p < 0.2814324236.")


if __name__ == "__main__":
    main()
