"""Exact finite tests for the spectral budget and the two matching constructions."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O")
half = F(1,2)

def evaluate(d, p, weights, R):
    a,b,c,e = map(F, weights)
    assert min(weights)>0 and max(weights)<=R*min(weights)
    n,m = d*(d+1)//2, d*(d-1)//2
    k = F(m,n)
    s,v = (1-p)/2, (1+p)/2
    U,V = 3*a-b, e-3*c
    assert U>=V and U+k*V>=0 and a+b>=k*(c+e)
    plus,minus = 3*a+b,3*c+e
    D = s*plus+v*minus
    q = D/(n*plus+m*minus)
    f = (s*b+v*e)/D
    assert 0<q<=1 and half<f<=1 and f==half+(v*V-s*U)/(2*D)
    return q,f

p = F(25,2097)
assert (1+3*p)/(3+p)==F(543,1579) and 0<p<F(3,31)
assert evaluate(3,p,(1,2,1,4),4)==(F(12607,106947),half+F(25,25214))
print("d=3, p=25/2097, R=4: q=12607/106947, f=1/2+25/25214.")
tests = 0
for d in [3,4,5,6,12,100,10003]:
    k = F(d-1,d+1)
    for p in [F(1,100000),F(25,2097),F(3,31),half,F(19,20),F(999,1000)]:
        s,v = (1-p)/2, (1+p)/2
        D = v+s*(3*k+1)/2
        lam = s*D/(6*p*(v+s*k))
        R0 = 5000000*d*(d*(d-1)//2)*(1+1/lam)
        assert R0>=max(6,1/lam,8/s)
        for R in [F(3001,1000),F(41,10),3+F(4,d),F(6),F(30),R0,2*R0]:
            eps = min(R-3,F(4,d))
            q,f = evaluate(d,p,(1,3-eps,1,3+eps),R)
            assert f==half+p*eps/(2*(6+p*eps))
            if R>=3+F(4,d):
                x = 1/(R-3)
                A = k*(1+4*x)
                _,g = evaluate(d,p,((1+A)/4,(3*A-1)/4,x,1+3*x),R)
                assert g==half+p/(2*(D+6*(v+s*k)/(R-3)))
                assert g>=f
                assert (v/(v+3*k*s)>g)==(R<4*p/(s*(3*k-1))-1)
                assert (v-3*k*s)*D-p*(v+3*k*s)==-3*s*(3*k-1)*(v+s*k)/2
            tests+=1
print(tests, "exact cases passed.")
