"""Exact checks for the single-edge invariant-cost obstruction."""
from fractions import Fraction as Q
import sympy as s


def check(t, v, u, answer):
    half = Q(1, 2)
    y2 = u*(1-u)
    c = t*v+(1-t)*(u-half)
    assert 0 < min(t, v, u) and max(t, v, u) < 1 and c > 0
    weights = tuple(x/(1+2*c) for x in (t*v, t*(1-v), 1-t, 2*c))
    assert sum(weights) == 1 and min(weights) > 0
    assert sum(a*b for a,b in zip(weights, (1, 0, u-half, -half))) == 0
    assert y2 == Q(1,4)-(u-half)**2
    floor = t*v*(1-v) + (t*(1-t))**2*y2/(1-t*t)
    sub = (t*v-(1-t)*y2)/2
    margin = (1-t)*(half+t*t/(1+t))*y2 - t*v*(v-half)
    assert margin == floor-sub and margin > 0
    assert 1-2*weights[0] == answer < half
    print("weights", weights, "margin", margin/(1+2*c), "p", answer)
    return weights, margin/(1+2*c)


weights, margin = check(Q(5,7), Q(5,9), Q(1,9), Q(49,99))
assert weights == tuple(Q(i,99) for i in (25,20,18,36))
assert margin == Q(1,3402)
check(Q(191,250), Q(5519,10000), Q(16,125), Q(1030520,2084649))

# Opposite end in x=t n, real n=e_3, transverse y=Y e_1.
t, a, Y = s.symbols("t a Y", real=True)
n = s.Matrix([0,0,1])
y = s.Matrix([Y,0,0])
alpha = s.sqrt(1-t*t)
h = t*a*n + (1-t)*s.I*y
def switch(h, n):
    return n.dot(h)*n + (h-n.dot(h)*n-s.I*t*n.cross(h))/alpha
mid = (switch(h,n)+switch(-h,-n))/2
assert (mid-t*(1-t)*n.cross(y)/alpha).applyfunc(s.simplify) == s.zeros(3,1)
assert s.simplify(mid.dot(mid)-t*t*(1-t)*Y*Y/(1+t)) == 0

# Bell matrices with one real rotation, both orientations.
g = s.symbols("gamma", real=True)
R = s.Matrix([[s.cos(g), -s.sin(g)], [s.sin(g), s.cos(g)]])/s.sqrt(2)
M = s.eye(2)/s.sqrt(2)
pauli = [s.Matrix([[0,1],[1,0]]), s.Matrix([[0,-s.I],[s.I,0]]), s.diag(1,-1)]
for X, Z in ((M,R), (R,M)):
    B = X.H*Z*X.T*Z.conjugate()
    c = s.trace(B)
    z = s.Matrix([s.trace(S*B) for S in pauli])
    assert s.trigsimp(c-s.cos(2*g)/2) == 0
    assert z.applyfunc(s.re) == s.zeros(3,1)
    assert s.trigsimp(z.dot(z)-c*c+s.Rational(1,4)) == 0
print("Opposite frames and both flat leaf orientations verified")
