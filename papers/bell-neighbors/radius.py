"""Verify the two-thirds overlap radius with exact integer arithmetic."""
from math import comb, factorial
import numpy as np
import sympy as s
from sympy import Rational as Q
r, y, j = s.symbols("r y j")


def coefficients(f):
    """Bernstein coefficients multiplied by the product of the degree factorials."""
    p = s.Poly(f, r, y, j, domain=s.ZZ)
    degrees = p.degree_list()
    a = np.zeros([k + 1 for k in degrees], dtype=object)
    for t, q in p.terms():
        a[t] = int(q)
    for i, k in enumerate(degrees):
        mat = np.array([[comb(h, l)*factorial(l)*factorial(k-l)
                         for l in range(k+1)] for h in range(k+1)], dtype=object)
        b = np.moveaxis(a, i, 0)
        translated = (mat @ b.reshape(k+1, -1)).reshape(b.shape)
        a = np.moveaxis(translated, 0, i)
    return a


def split(a, i):
    """Split coordinate i at 1/2 and multiply both children by 2^n."""
    h = np.moveaxis(a, i, 0)
    n = len(h)-1
    u, v = np.zeros_like(h), np.zeros_like(h)
    for k in range(n+1):
        u[k] = h[0]*(1 << (n-k))
        v[n-k] = h[-1]*(1 << (n-k))
        h = h[1:] + h[:-1]
    return np.moveaxis(u, 0, i), np.moveaxis(v, 0, i)




U = Q(2, 3)
V = Q(39, 50)
Z = Q(9, 25)
v, t, e, m, E = s.symbols("v t e m E")
I = s.eye(2)
N = s.diag(1, -1)
X = s.Matrix([[0, 1], [1, 0]])
D = I + v*N
J = I + e*N + m*X
L = (1+t)*(2 + v*v/4 - (1-v*v)*m*m)/4
C = 9*U*U/16
g = L - C*(1-m*m)
pn = C*(1-m*m)*e
px = C*(1-m*m-4*v*e/3)*m
det = g*g - pn*pn - (1-v*v)*px*px
F = D*(g*I+pn*N)+(1-v*v)*px*X
M = (m*(I+2*v*N)+3*X)/8
B = (v*I+(4-2*v*v)*m*X*N+v*m*X)/8


def W(K):
    return s.trace(F*K*J*K.T)/2


def lower(name, value, square):
    f = V**2*r/(1+r)
    value, square = value(f), square(f)
    p = 27*(1-square)**2*value**2 - (4*value**2-1-square)**3
    for q in s.fraction(s.cancel(p)):
        if not q or min(s.Poly(q, r).all_coeffs()) < 0:
            raise ArithmeticError(name)
    print(name, "OK")


def cube(p):
    poly = s.Poly(p, m, e, t, v)
    if any(i[0] % 2 for i, h in poly.terms()):
        raise ArithmeticError("Odd power of sigma")
    ans = sum(h*(r*r*(1-E*E))**(i//2)*(E*r)**l*r**k*(V*y)**b
              for (i, l, k, b), h in poly.terms()).subs(E, 2*j-1)
    denominator, integral = s.Poly(ans, r, y, j).clear_denoms()
    if denominator <= 0:
        raise ArithmeticError("Denominator")
    return coefficients(integral.as_expr())


def check(a, depth=0):
    if a.min() > 0:
        return 1
    if depth >= 3:
        raise ArithmeticError("Nonpositive coefficient")
    return sum(check(child, depth+1) for child in split(a, depth))


if __name__ == "__main__":
    lower("Payment", lambda f: 1-f/4, lambda f: f+f*f/4)
    lower("Contrast", lambda f: 1-Q(3, 2)*Z**2*f/(1-Z**2*f), lambda f: f)
    delta = det-U*U*(2*W(M)+Q(3, 2)*W(B)+Q(3, 4)*(Q(61, 100)-m*m/8)**2*W(I))
    for label, p in (("g", g), ("det", det), ("residual", delta)):
        a = cube(p)
        print(label, a.shape, check(a))
