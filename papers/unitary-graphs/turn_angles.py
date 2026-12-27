"""Four-graph angles certificate. Python 3 and SymPy, with assertions enabled."""
from math import comb
from fractions import Fraction as Q
import sympy as s
assert __debug__
z,b,m,y,t,h = s.symbols('z b m y t h')
root = s.sqrt(2)
alpha = s.Rational(68300689014524,10**14)
beta = alpha+s.Rational(1,10**14)
r0 = s.Rational(14142135623730950,10**16)
r1 = r0+s.Rational(1,10**16)
assert r0**2 < 2 < r1**2
base = s.expand(1-(1-(2-root)*m)**4-4*m**4)
assert base.subs(m,alpha)>0>base.subs(m,beta)
C = m*(4*(1-y)+z*(4*y**3-2*y))
F = s.expand(1-(1-C/2)**4-4*m**4*z*((4-z)/3)**3)
F = F.subs(y,root/2+(1-root/2)*b)
def floor_term(x,l):
    u,v = map(Q,s.expand(x).as_coeff_Add()[:1]+(s.expand(x).coeff(root),))
    assert x.expand() == s.Rational(u)+s.Rational(v)*root
    a = u+v*Q(r0 if v >= 0 else r1)
    return a*Q(alpha if a>=0 else beta)**l
for w,k0 in [(1-t,t*h),(1-t*h,t)]:
    P=s.Poly(F.subs({z:w,b:k0}),t,h,m,extension=root)
    n,k,_=P.degree_list()
    assert s.expand(P.as_expr().subs(t,0)-base)==0
    assert P.as_expr().diff(t).subs(t,0)==0
    assert s.expand(P.as_expr().subs({t:1,h:1}))==0
    data=[(floor_term(x,l)/comb(n,i)/comb(k,j),i,j) for (i,j,l),x in P.terms()]
    checks=[(sum(x*comb(r,i)*comb(u,j) for x,i,j in data),r,u)
            for r in range(2,n+1) for u in range(k+1) if (r,u)!=(n,k)]
    assert min(checks)[0]>Q(1,1000)
    print((n,k),len(checks),"positive, lower bound on minimum",float(min(checks)[0]),min(checks)[1:])
