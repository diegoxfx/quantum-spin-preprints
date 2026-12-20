"""Pinching identities for four moves. Requires SymPy."""
from sympy import symbols, sqrt, simplify, diff, hessian, det, factor, expand
if not __debug__: raise RuntimeError("Run without -O")
s,d,k,R,h,r,w,t=symbols("s d k R h r w t",positive=True)
f=w*k/(w*(s-w)-k)
assert simplify(diff(f,w)-k*(w**2-k)/(w*(s-w)-k)**2)==0
cost=k/(s-2*sqrt(k))
assert factor(det(hessian(cost,(s,k))).subs(k,t*t)+(s-t)/(s-2*t)**5)==0
Delta=sqrt(s**2-4*d)
b=(R**2-h**2)/4
g=d+b+(s*R+Delta*h)/2
assert simplify(diff(b,h)+diff(g,h)/(2*r) -(-h/2+(Delta-h)/(4*r)))==0
assert simplify(diff(g,d)/(2*r)+r/2-1 -((r-1)**2-h/Delta)/(2*r))==0
assert simplify((r-1)**2*(2*r+1)-1-r*r*(2*r-3))==0
b=b.subs(h,Delta/4)
g=g.subs(h,Delta/4)
E=expand(b-(3*k-d)/2)
G=expand(g-9*(d-k)/4)
print(factor(E),factor(G))
assert simplify((G+3*E)*16-((4*R+s)**2-36*k))==0
for eq in (E,G):
 assert simplify(eq.subs({R:(6*sqrt(k)-s)/4,d:(5*k+s*sqrt(k))/3}))==0
print("OK")
