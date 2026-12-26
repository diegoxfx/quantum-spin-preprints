"""Rational angular bounds for two patterns. Standard Python 3, assertions enabled."""
from fractions import Fraction as R
from math import factorial as fac
if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
def taylor(x,n):
    return sum((-1)**(j//2)*x**j/fac(j) for j in range(n%2,n+1,2))
a,b=R('0.26801'),R('0.26802')
rt,RT=R('1.4142135623'),R('1.4142135624')
assert rt**2<2<RT**2
def bounds(x,y):
    c,C=taylor(y,10),taylor(x,12)
    s,S=taylor(x,11),taylor(y,13)
    q,Q=c*s,C*S
    P=1+c**3+s**3
    PP=1+C**3+S**3
    H=1+(c+s)/RT
    HH=1+(C+S)/rt
    h=1+(c-S)/RT
    L=q*(1+c+s)
    LL=Q*(1+C+S)
    return c,C,s,S,q,Q,P,PP,H,HH,h,L,LL
for z in (a,b):
    c,C,s,S,q,Q,P,PP,H,HH,h,L,LL=bounds(z,z)
    lo=P-R(3,4)*Q**2+q**3/6-HH
    hi=PP-R(3,4)*q**2+Q**3/6-H
    assert (lo>0 if z==a else hi<0)
c,C,s,S,q,Q,P,PP,H,HH,h,L,LL=bounds(a,b)
assert 1/(2*H)<R('0.267507')
assert 1/(2*HH)>R('0.267505')
assert 2*(S+S**2)<c**3 and 2*Q<1-2*S**2
u=R('.09')
v=R('.292')
assert min((1+c-PP)/(2*b),(2-PP)/(3*b))>u
assert HH*(HH/h-1)/(6*a)<v
# a_0 = (H-A)/(2H-A)
A=P-LL
AA=PP-L
al=(H-AA)/(2*HH-A)
au=(HH-A)/(2*H-AA)
assert R('.218')<al<au<R('.219')
au=R('.219')
x=(1-au)*u-2*au*v
y=(1-au)*u
assert x<0<x+y
assert H+x*3*b>0 and H*(x+y)+x*y*3*b>0
# Negative product of the three sines.
P0=2-b**2/2-(b/3)**3
L0=Q+S
E0=b**2/2+(b**2+2*(b/3)**3)/6
assert P0>L0>E0
assert (P0-L0)*(P0+L0-E0)>HH**2
# The root may be chosen in this narrower interval.
# Alternating series bounds of orders 18/20 and 19/21.
r2,R2=R('1.4142135623730950488'),R('1.4142135623730950489')
assert r2*r2<2<R2*R2
left,right=R('0.26801201179411753'),R('0.26801201179411754')
assert a<left<right<b
def fine(x,y):
    c0,c1=taylor(y,18),taylor(x,20)
    s0,s1=taylor(x,19),taylor(y,21)
    q0,q1=c0*s0,c1*s1
    low=c0**3+s0**3-R(3,4)*q1**2+q0**3/6-(c1+s1)/r2
    high=c1**3+s1**3-R(3,4)*q0**2+q1**3/6-(c0+s0)/R2
    return low,high,1/(2*(1+(c1+s1)/r2)),1/(2*(1+(c0+s0)/R2))
assert fine(left,left)[0]>0>fine(right,right)[1]
_,_,f0,f1=fine(left,right)
assert R('.2675062821438766')<f0<f1<R('.2675062821438767')
print("OK. For two patterns, 0.2675062821438766 < 1/(2H) < 0.2675062821438767.")
