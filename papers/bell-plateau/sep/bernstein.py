"""Bernstein control tables for the angular coefficient functions."""
from polynomial import *
from math import comb, lcm

def controls(F,k=0,n=1,d=20):
    """Integer coefficients over S, plus a shared l1 error in these units."""
    h=Fr(1,n)
    x=(2*k+1)*h-1
    den=lcm(*(comb(d,j) for j in range(d+1)))
    coeff=[[sum((-1)**(j-q)*comb(i,q)*comb(d-i,j-q)for q in range(j+1))
            *(den//comb(d,j)) for j in range(d+1)] for i in range(d+1)]
    out=[{}for i in range(d+1)]
    err=0
    for e,v in F.items():
        assert sum(e[:3])<=4 and sum(e[3:])==2
        if sum(e[:3])+sum(e[4:])<2:
            # The exact value and first derivatives vanish by stationarity.
            assert v.l<=0<=v.h and v.mag()<S//10**15
            continue
        v=v.restrict(x,h) if n>1 else v
        err+=sum(map(abs,v.p[d+1:]))+v.r+1
        for z,row in zip(out,coeff):
            z[e]=sum(p*q for p,q in zip(v.p,row))//den
    return out,err
