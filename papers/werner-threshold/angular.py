"""Exact enclosures for the angular correction."""
from fractions import Fraction as Q
from math import isqrt
g=Q(45,16)
P0=Q(93,500)
P1=Q(51,100)
scale=10**12
def root(x):
    n=isqrt(x.numerator*scale**2//x.denominator)
    return Q(n,scale),Q(n+1,scale)
def bound(l,r,case):
    # l <= e <= r, L is increasing
    L=root(l*(1+(g-1)*l)/(1+g))[0]
    H=root(r*(1+(g-1)*r)/(1+g))[1]
    if case==0:
        a=A=Q(0)
        b,B=1-r,1-l
    else:
        a,A=Q(5,6)-r,Q(5,6)-l
        b=B=Q(1,6)
    # S+ = sqrt(2e-1) sqrt(Z), Z=(1-e+g)(L-a+b)/[(1+g)(L+1-e)]
    z=root((1-r+g)*(L-A+b)/((1+g)*(H+1-l)))[0]
    s=root(2*l-1)[0]*z
    p=root(2*r-1)[1]*H/(2*l*z)
    t=B/(L-A+s)
    if case==0:
        m=p
        v=t
        j=0
    else:
        y=root((L+a)**2-B**2)[0]
        Y=root((H+A)**2-b**2)[1]
        m=(2*r-1)*H/(2*l*y)
        v=B/(L+a+y)
        j=p*t-(2*l-1)*L*b/(2*r*Y*(H+A+Y))
    i=p+m-(2*l-1)/l
    k=p*t*t+m*v*v
    return i<P0 and i+k<P1 and (P0-i)*(P1-i-k)>=2*j*j
def certify(l,r,case,n=0):
    if bound(l,r,case):
        return 1
    if n==24:
        raise ArithmeticError((l,r,case))
    m=(l+r)/2
    return certify(l,m,case,n+1)+certify(m,r,case,n+1)
if __name__=='__main__':
    for case in (0,1):
        print('angular',case,certify(Q(1,2),Q(5,6),case))
