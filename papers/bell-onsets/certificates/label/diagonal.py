from fractions import Fraction as F
from itertools import product
from math import comb

def blocks(m,v,a,t,p,q,i,j,k):
    h,z,f,g=(m,1),(m,-1),(1,-m),(-1,-m)
    I=((1,0),(0,1))
    Z=(1,-1)
    d=(a,(1+t*t)/a)
    n=(v,1/v)
    def col(s,u):
        A=I[u]
        H=s*Z[u]
        def entry(x,y,r):
            V=A[x]*z[y]*f[r]+H*h[x]*A[y]*g[r]
            B=(A[x]*z[y]+H*z[x]*A[y])*h[r]
            E=(A[x]*h[y]+H*h[x]*A[y])*z[r]
            return V,(0*m+B-E)/2,(0*m+B+E)/2
        return {l:entry(*l) for l in product(range(2),repeat=3)}
    def entry(L,R,D):
        out=0
        for (x,y,r),(V,B,E) in L.items():
            W,H,_=R[x,y,r]
            out+=V*W*(1-i*(Z[x]+Z[y])-k*(Z[D]+Z[r]))-j*(V*H+W*B)
            for u,w in product(range(2),repeat=2):
                W,H,J=R[u,w,r]
                X=V+p*B
                Y=W+p*H
                if x==u and y==w:
                    val=d[x]*d[y]*(X*Y+q*q*E*J)
                elif x!=u and y!=w:
                    val=-t*t*Z[x]*Z[y]*(X*Y+q*q*E*J)
                else:
                    val=t*q*(Z[x]*d[y] if x!=u else Z[y]*d[x])*(E*Y-X*J)
                out-=n[D]*n[r]*val
        return out
    cols=[[col(s,u) for u in range(2)] for s in (1,-1)]
    return [[entry(C[u],C[w],D) for u,w in ((0,0),(0,1),(1,1))]
            for D in range(2) for C in cols]

def controls(m0,v,a,t,p,q,i,j,k):
    # Replace x by t/(1+t) in the degree-four interpolation at x=l/4.
    T=[sum(blocks(m0+(3-m0)*l/4,v,a,t,p,q,i,j,k),[]) for l in range(5)]
    for r in range(5):
        yield [sum(T[l][s]*weight(l,r) for l in range(5))/comb(4,r)
               for s in range(12)]

def weight(l,r):
    poly=[F(1)]
    for j in range(5):
        if j==l: continue
        poly=[(-j*a+(4-j)*b)/(l-j) for a,b in zip(poly+[0],[0]+poly)]
    return poly[r]
