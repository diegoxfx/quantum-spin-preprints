"""Exact endpoint tests for a 3/10 spectral contact threshold."""
from fractions import Fraction as F
from math import comb

class P(tuple):
    def __new__(cls,*terms):
        return tuple.__new__(cls,map(F,terms))
    def __add__(self,b):
        if not isinstance(b,P): b=P(b)
        t=[F(0)]*max(len(self),len(b))
        for a in (self,b):
            for i,v in enumerate(a): t[i]+=v
        return P(*t)
    __radd__=__add__
    def __neg__(self):
        return P(*[-x for x in self])
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return b+(-self)
    def __mul__(self,b):
        if not isinstance(b,P): return P(*(b*x for x in self))
        t=[F(0)]*(len(self)+len(b)-1)
        for i,x in enumerate(self):
            for j,y in enumerate(b): t[i+j]+=x*y
        return P(*t)
    __rmul__=__mul__
    def __call__(self,x):
        s=F(0)
        for c in self[::-1]: s=s*x+c
        return s

def positive(p,a,b):
    # coefficients of (1+t)^n p((a+bt)/(1+t)) divided by binom(n,k)
    u=p(P(a,b-a))
    n=max(4,len(p)-1)
    if any(u[n+1:]): raise ValueError('unexpected polynomial degree')
    co=[sum(u[j]*F(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
    if min(co)<=0: raise ValueError((a,b,p,min(co)))
    return min(co)

if __name__=="__main__":
    m=P(0,1)
    r=F(14,3)*m-1
    cut=F(2,9)
    for desc,x,y,low,high in (
       ('equal',F(8,7)*m,F(8,7)*m,F(0),F(1,4)),
       ('large',2*m,P(0),F(0),F(3,14)),
       ('cut',2*m-F(8,9)*r,F(32,27)*r,F(3,14),F(1,4))):
        dx=2-(1-m)*(1+x)
        dy=2-(1-m)*(1+y)
        X=m*(1+x)*dy
        Y=m*(1+y)*dx
        D=7*dx*dy
        L=10*Y-3*X
        K=9*X-2*Y
        T=D-L-2*K
        V=3*D-5*L-6*K
        G=(6*D-L)*T*r-2*m*L*L
        print(desc, 'T',positive(T,low,high),'V',positive(V,low,min(cut,high)))
        if cut<high: print(desc,'G',positive(G,cut,high))
    print('Verified all three endpoint cases.')
