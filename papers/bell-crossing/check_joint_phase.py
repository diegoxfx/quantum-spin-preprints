"""Exact coefficient and discriminant checks for the adjacent phase product."""
import sympy as S

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


a,b,c=S.symbols('a b c')
g=1+a
p=(1+g)/2+b
x=p+c
y=x*x-p*p
r=g*g-1
delta=2*x*g-1-p*p
B=2*x*g+4*(x*x+y)+1
P=S.Poly(4*(16*x*g*B*y+32*x**3*(x+p)*r-16*x**2*p*p*y-B*B*delta),a,b,c)
z=S.symbols('z')
f=4*(x*z+g*y)**2-delta*(B*z-2*x*(x+p)*r+p*p*y)
assert S.cancel(f.subs(z,S.solve(S.diff(f,z),z)[0])-delta*P.as_expr()/(64*x*x))==0
assert P.domain==S.ZZ
assert all(v>0 for v in P.coeffs())
assert len(P.terms()) == 78 and P.degree_list() == (6, 6, 4)
assert (min(P.coeffs()), max(P.coeffs())) == (4, 5552)
print('degrees',P.degree_list(),'terms',len(P.terms()),'coefficient range',min(P.coeffs()),max(P.coeffs()))
