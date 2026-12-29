"""Verify the polynomial bound for a unitary response in dimension two."""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb, lcm
from itertools import product
import numpy as np
R,o,t,w,v=ring("o,t,w,v",QQ)
def poly(j,k):
    m=[o/5,(2+3*o)/10,(1+o)/2][j]
    d=(m if j<2 else 1-m)*t
    x=m+d
    y=m-d
    Q=(1+m-d**2/2)/2
    L=1+x
    z=d+d**2/2
    H=9*m/4 if j==0 else 1-Q
    # L is a shared positive denominator for h, mu, u and the two caps.
    h=w*z if k==0 else z*(1-w)+w*H*L
    mu=L-h
    u=mu+2*h*v
    A=1-d
    n1=Q*L if k==0 else mu*(1+x)-Q*L
    n2=mu*(1+y)-Q*L
    a=Q*L-x*n1
    b=Q*L-y*n2
    f=mu-Q*L-(mu+Q*L)*x*x+2*x*n1
    g=2*u-mu-Q*L-(mu+Q*L)*y*y+2*y*n2
    P=mu*(a*A+b)**2-(2*L-u-Q*L)*(2*mu*(f*A**2+g)+(u-mu)**2)
    return P
def bern(p,z=18):
    n=tuple(max(i[a] for i in p) for a in range(4))
    # Raise the degrees in w and v. All coefficients have one positive
    # common multiplier. Only signs are needed.
    n=n[:2]+(z,z)
    F=np.zeros(tuple(i+1 for i in n),dtype=object)
    den=lcm(*(int(x.denominator) for x in p.values()))
    for I,x in p.items():
        F[I]=int(x*den)
    for axis,d in enumerate(n):
        L=lcm(*(comb(d,k) for k in range(d+1)))
        M=np.array([[comb(i,k)*(L//comb(d,k)) for k in range(d+1)] for i in range(d+1)],dtype=object)
        F=np.moveaxis(np.tensordot(M,F,axes=(1,axis)),0,axis)
    return F

def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    print("chart cap | shape | zeros | negatives")
    for j,k in product(range(3),range(2)):
        F=bern(poly(j,k))
        print(j,k,F.shape,int((F==0).sum()),int((F<0).sum()))
        assert (F>=0).all()
        # At t>0 the last t-index has positive Bernstein weight.
        # The first chart excludes o=0, and the last excludes o=1.
        for i in ([F.shape[0]-1],[0,F.shape[0]-1],[0])[j]:
            assert (F[i,-1,:,:]>0).all()
    print("OK")

if __name__=="__main__":
    main()
