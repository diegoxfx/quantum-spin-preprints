"""Exact checks for the posterior bound on local crossing. Python 3.10+, no -O."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable Python assertions (run without -O)")

# Posterior correction.
lam,delta,d,r0=map(F,('.08','.17189','.17190','.025046'))
r1=F('.910264')
B=r0+r1
theta=2*lam*B
alpha=1/(1-d)
assert 0<lam<delta<d<F(1,2) and lam<=F(1,10)
assert lam<theta<delta and (1-lam/delta)*theta>=lam
assert (1-theta+lam)*(r1+theta*B/(1-theta))>=1
c=3/(1+3*theta)
kap=2*lam*r0/(1-theta)
assert theta-lam>4*kap and (2+c)*lam<=F(1,2)
def poly(s):
    return ((1-theta*s)+lam*s)*(r0+r1*s)-(1-theta*s)*(s-kap*s*(1-s)+2*c*lam*r0*(1-s)**2)
for i in range(128):
    a=F(i,128)
    x,y,z,t=[poly(a+F(k,384)) for k in range(4)]
    assert min(x,t,18*y-9*z-5*x+2*t,18*z-9*y-5*t+2*x)>0
phase=(4*lam+1-theta-1/B)/(1-theta)
xi=phase-lam*alpha
assert xi>=0

# The fixed response to be excluded and the supporting line in Q.
p,h,K=map(F,('.3003','6.212','.7840'))
L=1-2*p
bs=p/L
Q=(1-p)**2/(2*(1-p)+L-2*p*p/L)
B2=F('.81'); assert 0<lam/delta<1
C4=alpha*(1+bs)**2-B2*B2
four=16*lam*C4
assert 0<Q<L and C4>0

def root(x):
    m=10**12
    return F(isqrt(x.numerator*m*m//x.denominator),m)

def beta(r):
    if r>=F(4,5):return 2*(1-r)
    return (3*root(1-r*r)-1)/2
def gain(r):
    return min(2*(1-r),F(3,2)*r*root((1-r)/(1+r)))
def shape(r):
    if r>=F(4,5):return 1/r-beta(r)/(1-beta(r))
    return 1-(root((1-r)/(1+r))+F(1,10**12))/r

lines=(Path(__file__).parent/'table.tex').read_text(encoding='ascii').splitlines()
N=len(lines)
assert N==16
step=F('.45')/N
grid=[F('.55')+j*step for j in range(N+1)]
assert grid[-1]==1
rows=[]
cost=slope=F(0)
for i,line in enumerate(lines):
    index,t,e=map(int,line.strip(" \\").split("&"))
    assert index==i and min(t,e)>=0
    t,e=F(t,10**6),F(e,10**6)
    u,v=grid[i:i+2]
    m=(u+v)/2
    b=min(F('.71'),F('.698')-F('.44')*(m-F('.8')))
    X=e/(2*b*b)
    f=(1-m)/m
    k=1/(m*m)
    if i==N-1:
        f=1-m
        k=F(1)
    assert b>0 and f-k*step/2>=0
    c0=X/8
    c2=X*(2*b*b+4*b+F(7,8))
    D=(2*b*b+1)*L-4*b*p+p/4
    rows.append((m,t,e,c0,c2,f,k))
    slope+=step*(1-m)*(t+e)
    cost+=step*f*X*D

# Exact integration of the quadratic part at the interval endpoints.
def sums(z):
    value=h*z*z-K
    for m,t,e,c0,c2,f,k in rows:
        value+=step*f*(c0+c2*z*z)
    out=[value]
    for m,t,e,c0,c2,f,k in rows:
        value+=step*(t*(m-z)+e*(m-2*z+z*z)-f*(c0+c2*z*z))
        out.append(value)
    return out

prefix={z:sums(z) for z in (0,1,-1)}
def integral(i,z,r):
    m,t,e,c0,c2,f,k=rows[i]
    a=(grid[i]+r)/2
    return (prefix[z][i]+(r-grid[i])*(t*(a-z)+e*(a-2*z+z*z)
            -(f+k*(m-a))*(c0+c2*z*z)))

def interval_min(a,b,c,l,r):
    if a>0 and -2*a*r<=b<=-2*a*l:
        return c-b*b/(4*a)
    return c+min(l*(a*l+b),r*(a*r+b))

def interp(v,y0,y1):
    return (1-v)*y0+v*y1

parts=16
ends=[F(i,32) for i in range(33)]
zones=[(l,r,four*(l*l+r*r),four*l*l*r*r) for l,r in zip(ends,ends[1:])]
margins=[]
for i in range(N):
    for part in range(parts):
        r0=grid[i]+step*part/parts
        r1=r0+step/parts
        dl=shape(r0)
        assert 0<=dl<=1
        ref=F('.134')
        y0=((r0+r1)/2-ref)/(1-ref)
        den=(2-dl*y0)**2
        t0=-dl*y0**2/den
        t1=2/den
        b0,b1=beta(r0),beta(r1)
        g0,g1=gain(r0),gain(r1)
        def check(z,v):
            r=interp(v,r0,r1)
            return (integral(i,z,r)+interp(v,b0,b1)*(1-z)**2+
                    interp(v,g0,g1)*(1-z)*(t0*(1-z)+t1*(r-z)))
        # Degree-two Bernstein coefficients in the level r.
        left,right,mid=([check(z,v) for z in (0,1,-1)] for v in (0,1,F(1,2)))
        center=[2*m-(a+b)/2 for a,b,m in zip(left,right,mid)]
        for c,u,v in (left,center,right):
            a=(u+v)/2-c
            b=(u-v)/2
            for l,r,D,E in zones:
                # z^4 <= (l^2+r^2)*z^2 - l^2*r^2 on this subinterval.
                value=interval_min(a-D,b,c+E,l,r)
                assert isinstance(value,F)
                margins.append(value)

lo=(K*(1-Q)-h*(L-Q)-cost-Q*slope)/16
hi=2*L*(1-lam/delta)*(B2-bs)**2+L+p/4-2*p*p/L+xi*(2*(1-p)-(1-p)**2/Q)+lam*(C4*Q-2*alpha*bs*(1-p))
match=(h-K-slope)/16-xi*(1-p)**2/Q**2-lam*C4
print("polynomial checks, minimum:",len(margins),float(min(margins)))
print("slope gap:",float(match))
print("lower, upper, difference:",float(lo),float(hi),float(lo-hi))
assert all(isinstance(y,F) for y in (match,lo,hi))
assert len(margins)==3*parts*32*N and min(margins)>F('.000265')
assert match>F('.000141') and lo>F('.012560') and hi<F('.012532')
print("Excluded response:",p)
