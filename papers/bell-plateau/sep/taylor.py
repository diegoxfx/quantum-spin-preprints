"""Univariate Taylor enclosures with an absolute remainder on [-1,1].
The scale is S. FLINT is used only for univariate integer convolution.
"""
from fractions import Fraction as Fr
from flint import fmpz_poly
from itertools import product
from pathlib import Path

DIR=Path(__file__).resolve().parent
S=10**90
N=54
if not __debug__: raise RuntimeError("Run without -O")

def up(q,d=S):return -((-q)//d)


class TM:
    __slots__="p","r","b"
    def __init__(self,p,r=0):
        p=tuple(p)
        assert r>=0
        assert len(p)<=N+1
        self.p=p
        self.r=r
        self.b=sum(map(abs,p))

    @property
    def l(self):return self.p[0]-self.dev()
    @property
    def h(self):return self.p[0]+self.dev()
    def dev(self):return self.b-abs(self.p[0])+self.r
    def mag(self):return self.b+self.r
    def mid(self):return Fr(self.p[0],S)
    def pad(self,r):return TM(self.p,self.r+r)

    def __neg__(a):
        return TM([-x for x in a.p],a.r)

    def __add__(a,b):
        if isinstance(b,int):
            return TM((a.p[0]+b*S,)+a.p[1:],a.r)
        if not isinstance(b,TM):
            return NotImplemented
        if a.b+a.r==0:return b
        if b.b+b.r==0:return a
        if len(a.p)<len(b.p):a,b=b,a
        return TM(tuple(x+y for x,y in zip(a.p,b.p))+a.p[len(b.p):],a.r+b.r)
    __radd__=__add__
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return (-a)+b

    def __mul__(a,b):
        if isinstance(b,int):
            return TM([x*b for x in a.p],a.r*abs(b))
        if not isinstance(b,TM):return NotImplemented
        if a.mag()==0 or b.mag()==0:return zero
        if len(a.p)<len(b.p):a,b=b,a
        if len(b.p)==1:
            if b.r==0 and b.p[0]%S==0:return a*(b.p[0]//S)
            w=[x*b.p[0]for x in a.p]
        else:
            w=list(map(int,(fmpz_poly(list(a.p))*fmpz_poly(list(b.p))).coeffs())) or [0]
        e=a.r*b.mag()+a.b*b.r+sum(map(abs,w[N+1:]))
        return TM([q//S for q in w[:N+1]],up(e)+min(len(w),N+1))
    __rmul__=__mul__

    def __truediv__(a,b):
        if isinstance(b,int):
            assert b>0
            return TM([q//b for q in a.p],up(a.r,b)+len(a.p))
        return a*b.inv()

    def __rtruediv__(a,b):return a.inv()*b

    def __pow__(a,n):
        assert isinstance(n,int) and n>=0
        if n==0:return one
        if n==1:return a
        v=a**(n//2)
        return v*v*(a if n%2 else 1)

    def inv(a):
        c=a.p[0]
        if c<0:return -((-a).inv())
        lower=c-a.dev()
        if lower<=0:lower=a.bounds(16)[0]
        assert lower>0,(float(a.mid()),float(a.dev()/S))
        if len(a.p)==1:
            return TM([S*S//c],1+up(S*S*a.r,c*lower))
        q=[S*S//c]
        for i in range(1,N+1):
            q.append(-sum(a.p[j]*q[i-j] for j in range(1,min(len(a.p),i+1)))//c)
        p=TM(q)
        err=(one-a*p).mag()
        return p.pad(up(err*S,lower))

    def bounds(a,n=16):
        if len(a.p)==1:return a.l,a.h
        q=[a.restrict(Fr(2*i+1-n,n),Fr(1,n)) for i in range(n)]
        return min(v.l for v in q),max(v.h for v in q)

    def restrict(a,c,d):
        # Replace z by c+d z, |c|+|d|<=1. c,d are exact fractions.
        assert abs(c)+abs(d)<=1
        den=c.denominator*d.denominator
        num=int(c*den);step=int(d*den)
        y=[a.p[-1]];mul=1
        for xi in reversed(a.p[:-1]):
            mul*=den
            y=([y[0]*num+xi*mul]+[y[i]*num+y[i-1]*step for i in range(1,len(y))]+[y[-1]*step])
        return TM([x//mul for x in y],a.r+len(y))

def const(n):return TM([S*n])
def frac(x):
    q=Fr(x)
    return const(q.numerator)/q.denominator
zero,one=const(0),const(1)
z=TM([0,S])
