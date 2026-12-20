"""Identities for the three-move optimum. Requires SymPy."""
from sympy import symbols, sqrt, Rational as Q, simplify, diff
if not __debug__: raise RuntimeError("Run without -O")
p,q,r,A,B,t=symbols("p q r A B t", positive=True)
d=sqrt(21)
L=(27-3*d)/40
K=2-4*L
assert Q(3,10)<L<Q(1,3) and 1-L<K and L/(1-L)>Q(3,7)
D=p-L+p*(1-L)-K*p*(1-p)
assert simplify(D**2-4*p**2*(p-L)*(1-L)
                -(119-21*d)/50*(p-1)*(p-Q(3,4))**2*(p-Q(3,7)))==0
f=A*t/(p+q*t)+B*(1-t)/(p+r*(1-t))
assert simplify(diff(f,t)-p*(A/(p+q*t)**2-B/(p+r*(1-t))**2))==0
arg=((p+r)*sqrt(A)-p*sqrt(B))/(r*sqrt(A)+q*sqrt(B))
val=(A*(p+r)+B*(p+q)-2*p*sqrt(A*B))/(p*(q+r)+q*r)
assert simplify(f.subs(t,arg)-val)==0
h=(5-d)/2
x,y=4*h/3,4*h
w=2/(4-x-y)
assert 0<w<1 and 0<h<1
assert simplify(w*(x+y)/2+(1-w)*2-1)==0
assert simplify(Q(3,4)*x/h-1)==0
assert simplify(y/4+Q(3,4)*y/(1-h)-1)==0
assert simplify(5*h-L*(x+y)-K)==0
assert simplify(w*5*h+(1-w)*2-(13+3*d)/20)==0
print((13+3*d)/20, float((13+3*d)/20))
