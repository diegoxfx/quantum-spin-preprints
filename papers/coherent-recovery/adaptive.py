"""Exact rational checks for the adaptive Bernoulli testing converse."""
from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise RuntimeError("Run without -O to enable the checks.")

def root(x):
    return F(isqrt(x.numerator*10**28//x.denominator),10**14)
def point(s):
    L=1+2*s*s
    q=2*s*s/L
    a=(1+root(q*(2-q)))/2
    w=1/(2*L)
    b=1-(1-s)**2*w
    return L,q,a,w,b
t=F('.97140452079103')
T=F('.97140452079104')
assert (2*t-1)**2<F(8,9)<(2*T-1)**2
def check(i,n):
    s,S=F(i,n),F(i+1,n)
    L,q,a,W,b=point(s)
    _,_,A,w,_=point(S)
    A+=F(1,10**14)
    D=1-s
    d=1-S
    V=(1+S)*(F(4,3)-q)/(6*L*(t+a-1))
    H=D*max(0,V-t*d*w)/(t*b)
    Y=V-t*d*w*(1+b)
    G=max(0,Y)**2/(4*a*w*t*b)
    Z=max(0,Y)*(1-a)+A*T*D**3*W**2
    # retain cancellation when Y<0
    if Y<0:Z=max(0,Y*(1-A)+A*T*D**3*W**2)
    U=Z*Z/(4*(1-T)*t*b*w*a*(1-A))
    return H+G,H/2+G,U
def run(n):
    m=[max(x)for x in zip(*(check(i,n)for i in range(n)))]
    print(n,list(map(float,m)))
    return m
limits=[F('.022'),F('.011'),F('.011')]
m=run(2048)
assert all(u<v for u,v in zip(m,limits))
B=F(0)
for _ in range(102):
    B+=max(F('.022')*(1-B),F('.011'),F('.011')*B)
lam=F('.3')
z=lam*t**102
risk=z/(1+B*z)
print('B, risk lower, maximum admissible risk:',float(B),float(risk),float(lam/20+F(1,5000)))
assert min(1,risk)>F('.015244')>lam/20+F(1,5000)

# Directed upper and lower bounds for the all-correct tests.
q=F(333,500)
A=(1+root(q*(2-q))+F(1,10**14))/2
b=(1+q/2+root(2*q*(1-q)))/2
print('103 trials: errors at most',float(A**103),float(1-b**103))
print('104 perfect-comparator trials: false positive at most',float(T**104))
assert A**103<F('.04975') and 1-b**103<F('.00004')
assert T**104<F('.04894')
