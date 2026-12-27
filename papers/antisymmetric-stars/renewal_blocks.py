"""Exact identities for the two-block cycle. Requires SymPy and assertions."""
import sympy as sp


def check(*expressions):
    for e in expressions:
        assert sp.simplify(sp.cancel(e)) == 0, e


u, h, z = sp.symbols("u h z", positive=True)
sigma = u+z
L = 2*u+z
n = z*L
M = L-u*z/h
U = (1/sigma,1/sigma)
A = (1/u,1/L)
B = (1/(u+h),h/((u+h)*z))
C = ((M-z)/(u*M),1/M)
G, H, I = (u,0), (u+h,0), (u-h,2*h)
check(u**2+n-sigma**2, u**2*A[0]+n*A[1]-sigma)
p0 = (u+h)*z/(h*sigma)
p1 = M/L
p2 = h/(u+h)
p3 = (u+h)*z/(h*M)
check(p1*p2*p3-z/L, h*sigma-(u+h)*z-u*(h-z), h*M-(u+h)*z-2*u*(h-z))
for old, passive, new, exitset, p in [
    (U,A,B,G,p0), (A,B,C,H,p1), (B,C,A,I,p2), (C,A,B,G,p3)
]:
    check(sum(m*x for m,x in zip(exitset,passive))-1)
    for v in (old,new):
        check(sum(m*x*y for m,x,y in zip((u*u,n),passive,v))-1)
    for x,y,m,d in zip(old,new,exitset,(u*u,n)):
        check(x-p*y-(1-p)*m/d)
print("Two blocks: all symbolic identities verified.")
