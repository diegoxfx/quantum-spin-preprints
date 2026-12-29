"""Rational certificate for the phase bound. No nonstandard packages required."""
from fractions import Fraction as F
from math import comb, isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")


def bernstein():
    # P(k,w) = (25-24k)(1-w k^3) -25 w k(1-w^2)(1-k^2)
    poly = {(0, 0): 25, (1, 0): -24, (1, 1): -25, (4, 1): 24,
            (1, 3): 25, (3, 3): -25}

    def coeff(a, b, d, i, m):
        return sum(F(comb(i, j)*comb(m, j), comb(d, j))*a**(i-j)*(b-a)**j
                   for j in range(min(i, m)+1))

    count = 0
    todo = [(F(0), F(1), F(0), F(1))]
    while todo:
        a, b, c, d = todo.pop()
        ok = all(sum(v*coeff(a, b, 4, i, m)*coeff(c, d, 3, j, n)
                     for (i, j), v in poly.items()) >= 0
                 for m in range(5) for n in range(4))
        if ok:
            count += 1
            continue
        assert max(b-a, d-c) > F(1, 256)
        if b-a >= d-c:
            todo.extend([(a, (a+b)/2, c, d), ((a+b)/2, b, c, d)])
        else:
            todo.extend([(a, b, c, (c+d)/2), (a, b, (c+d)/2, d)])
    print("Bernstein rectangles:", count)


# Closed intervals with outward rounding on an integer grid.
S = 1 << 80


def ceildiv(x, y):
    return -((-x)//y)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        x = box(other)
        return I(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-box(other))

    def __rsub__(self, other):
        return box(other)+(-self)

    def __mul__(self, other):
        x = box(other)
        p = (self.lo*x.lo, self.lo*x.hi, self.hi*x.lo, self.hi*x.hi)
        return I(min(p)//S, ceildiv(max(p), S))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.lo > 0
        return I(S*S//self.hi, ceildiv(S*S, self.lo))

    def __truediv__(self, other):
        return self*box(other).reciprocal()

    def __rtruediv__(self, other):
        return box(other)*self.reciprocal()


def box(x):
    if isinstance(x, I):
        return x
    p, q = x.numerator, x.denominator
    return I(p*S//q, ceildiv(p*S, q))


def root(x):
    t = box(x)
    assert t.lo >= 0
    return I(isqrt(t.lo*S), isqrt(t.hi*S)+1)


def square(x):
    low = max(0, x.lo, -x.hi)
    high = max(x.hi, -x.lo)
    return I((low*low)//S, ceildiv(high*high, S))


u, v = F(9, 10), F(69, 100)
K, L = 1+u*u, 1+v*v
kappa, a = F(123, 125), F(84699, 10000)
rt = root(2)
A = 6*root(K*L)-2*u*root(L)
B = (A+a/rt)/2
lam = root(L/K)
beta = root(K/L)
gamma = u/root(L)
H = root(K*L)/square(u/root(K)+v/root(L))


def constants():
    # Signed initial estimate.
    G1 = 2*u*(root(L)-v)
    assert (A/8-G1).lo > 0
    assert (beta-G1-F(1, 7)).lo > 0
    assert (A/2-F(28, 9)).lo > 0
    assert (2-lam*kappa).lo > 0
    # Main branch of the passive bound, tangent at 177/500.
    d = F(354, 1000)
    w = root(u*u+d)
    bound = root(L)*(d/w+(1-d)/(rt*u))
    slope = root(L)*((u*u+d/2)/(w*(u*u+d))-1/(rt*u))
    assert (1/kappa-bound+d*slope).lo > 0
    assert (1/kappa-bound-(1-d)*slope).lo > 0
    # Complementary branch.
    dmax = u*u*(F(25, 24)**2-1)
    assert dmax < F(69,1000)
    assert F(69,1000)*(F(415,1000)+F(586,1000))**2/(4*F(586,1000)) < F(3,100)
    assert (1/kappa-root(L/2)*F(103,100)/u).lo > 0
    # Discards by strong convexity.
    assert (4*u/root(2+v*v)-2*kappa-F(3, 10)).lo > 0
    c = F(961, 1000)
    w = root(2+v*v-2*c*c)
    val = 6*u*v-2*u*w+kappa*(1-c*c)-(a-6)*c
    slope = 4*u*c/w-2*kappa*c-(a-6)
    assert (val-F(5, 3)*square(slope)).lo > 0
    # Claimed physical probability.
    p = A/(4*B)
    assert (p-F(2799652153, 10**10)).lo > 0
    assert (F(2799652154, 10**10)-p).lo > 0
    print("Signed input, passive constants, discards and probability OK")


def lower_bound(k, r, t, first):
    # x=kX, y=kY, z=kZ. Compute the residual divided by k.
    X, Y = (box(1), square(r)) if first else (square(r), box(1))
    Z = r*t/rt
    y = k*Y
    s2 = 1-y/2
    s = root(s2)
    T = (2-y)*Y
    n = Y/4+X*s2/2
    m = X/2+Y/4-k*square(Z)/2
    # n and m omit the same summand s*Z. Collect its coefficient.
    err = 2*square(X/K-(n+s*Z)/L)+square(T/K-(m+s*Z)/L)
    cX = B-2*lam-beta*(s2+F(1, 2))-2*rt*s+gamma*(1-y)/2
    cY = B-lam*(2-y)-F(3, 4)*beta-rt*s+gamma/4-a/(2*rt*(1+s))
    cZ = (gamma-3*beta)*s-rt*(4-y)+a/rt
    return -F(3,10)*(X+Y)+cX*X+cY*Y+cZ*Z+(beta+gamma)*k*square(Z)/2-H*k*err


def success(first):
    todo = [(I(0, S), I(0, S), I(-S, S), 0)]
    count, depth = 0, 0
    while todo:
        k, r, t, level = todo.pop()
        b = lower_bound(k, r, t, first)
        if b.lo >= 0:
            count += 1
            depth = max(depth, level)
            continue
        assert level < 36, (k.lo/S, r.lo/S, t.lo/S)
        values = [k, r, t]
        i = level % 3
        w = values[i]
        h = (w.lo+w.hi)//2
        for half in (I(w.lo, h), I(h, w.hi)):
            values[i] = half
            todo.append((*values, level+1))
    print("Success chart", 1 if first else 2, "boxes", count, "max depth", depth)


if __name__ == "__main__":
    constants()
    bernstein()
    success(True)
    success(False)


delta = 4*root(L/K)+5*root(K)/v+10+abs(6-a)+3*u/v
omega = 2*root(K)/v+4
terminal = A+a/rt
assert (30-delta).lo > 0
assert (8-omega).lo > 0
assert (14-terminal).lo > 0
assert (37-208*(1+rt)/terminal).lo > 0
print("OK: coefficients 30, 8, 14 and 37.")
rho = terminal/(2*A)
z0 = A*(1-rho)/(4*root(L))
assert (F(40534, 100000)-2*(1-square(rho))).lo > 0
assert (F(365, 1000)-1+square(square(rho))).lo > 0
assert (root(K)-z0).lo > 0
assert (A*rho*(root(K)-z0)/(4*root(L))-F(16486, 10000)).lo > 0
assert (F(84708, 100000)-4*root(K)*z0+2*square(z0)).lo > 0
print("OK: four-edge restrictions.")
