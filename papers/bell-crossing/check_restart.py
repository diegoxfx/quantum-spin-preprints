"""Exact scalar certificate for the rank-three split and numerical checks."""
from fractions import Fraction as F
from math import comb
from random import Random

import sympy as sp

t, u = sp.symbols('t u')
a = 1-t*u
b = 4*(1-t)*u*(1-u)/a
cap = sp.Rational(901, 250)
q = sp.Poly(sp.cancel((cap-3*a-(3+10*t)**2*b/32)*a), u)
A, B, C = q.all_coeffs()
assert sp.expand(8*A+(2*t+1)*(50*t*t-33*t-9)) == 0
assert sp.expand(1000*B-(12500*t**3-5000*t**2-3979*t-1125)) == 0
assert C == sp.Rational(151, 250)
assert sp.simplify(q.eval(1)-(1-t)*(cap-3*(1-t))) == 0
for poly in (B+2*C, B.diff(t), B.diff(t, 2), B.diff(t, 3)):
    assert poly.subs(t, sp.Rational(4, 5)) > 0
poly = sp.Poly(10**6*(4*A*C-B**2), t, domain=sp.ZZ)
assert poly.degree() == 6
d = [int(poly.nth(j)) for j in range(7)]
checks = []
for i in range(40):
    for k in range(7):
        # Coefficient after the substitution (i+(i+1)y)/(50(1+y)).
        c = sum(x*50**(6-j)*sum(
            comb(j,l)*comb(6-j,k-l)*i**(j-l)*(i+1)**l
            for l in range(min(j,k)+1)) for j,x in enumerate(d))
        assert c > 0
        checks.append(c)
assert min(checks) == 12437500000000
assert (F(901,250)/F(23019,100000)-10)**2 < 32

# Verify the mean coefficients upon adding the matching bounds.
v = sp.sqrt(2)*(3+10*t)/8
w = 1/sp.sqrt(2)
k = 2*(2+v+2*w+v**2+2*w**2)
assert sp.simplify((k+k.subs(t, 1-t))/2-(10+4*sp.sqrt(2))
                   -sp.Rational(25,4)*(t-sp.Rational(1,2))**2) == 0
assert 2*w**2+2 == 3
rng = Random(11619)
for _ in range(500):
    x,y = (F(rng.randrange(10000),10000) for _ in range(2))
    # Real or complex off-diagonal blocks can only lower the determinant.
    coherence_sq = y*(1-y)*F(rng.randrange(10000),10000)
    weight = 1-x*y
    det = (1-x)*(y*(1-y)-coherence_sq)/(weight*weight)
    upper = 4*(1-x)*y*(1-y)/weight
    assert 0 <= 4*weight*det <= upper <= weight
    assert 3*weight+(3+10*x)**2*upper/32 <= F(901,250)
print("OK: 280 positive integer coefficients, minimum", min(checks),
      "and 500 rational filter checks")
