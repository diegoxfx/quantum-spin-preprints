"""Rational verification of finite robust bounds. No dependencies; run without -O."""
from fractions import Fraction as F
from math import factorial, isqrt
if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
def params(f):
    a=(3+f)/12
    c,s=(1-a*a)/(1+a*a),2*a/(1+a*a)
    b=F(119,1500)*(1-f)+F(3,20)*f-F(2,125)*f*(1-f)
    return a,c,s,b
def up(x):
    return F(isqrt(10**12*x.numerator//x.denominator)+1,10**6)
def check(j, n, M):
    f=F(j,n);g=F(j+1,n) if j<n else f
    a0,c1,s0,b0=params(f);a1,c0,s1,b1=params(g)
    k=(1+c0)/2;l=(1-c0)/2;w0=b0*c0;w1=b1*c1
    D1=1+w1+b1
    pi=F('.083')+F('.19')*g
    zeta=c0+(2*c0*c0+c0-1)*b0
    assert w0*(k*M-l)**2>D1*(2*M+2*a1*a1)
    mu=pi+(1-zeta)*M/2
    l0=(1-c1)/2
    A=l
    B=max(1-l0,(1/(16*l0*k)-l0*l0)/k)
    assert 8*(l0+c0*F('.8'))*(l0*F('.8')+(1-l)*F('.2'))>1
    assert B*(1+mu*M)<(339*s0*b0)**2*l0
    D0=1+(1+c0)*b0
    Z1=up((A+B)*(1+mu)/(2*s0**2*b0))
    Z2=up((w1+b1)/2)
    assert Z1**2 >= (A+B)*(1+mu)/(2*s0**2*b0)
    assert Z2**2 >= (w1+b1)/2
    C=F('10.4') if j==n else F(15)
    assert (C-F('2.45'))**2*D0>=8*(F('.708')*(Z1+Z2))**2
for j in range(1000):check(j,1000,39)
check(1,1,27)
print('Z bounds verified')
t=F('.04')
assert 1/(1-t*t)<F('1.001')**2
assert F('1.001')**2*t<F('.041')
e=F('1.001')
u=F('1.065')
assert (1+e*t)<u*(1-(1+2*e*t)*t/2)
assert u*t<F('.0427')
assert F('.708')**2>F(1,2)
h=F('1.60')
assert F('.708')*(e+u+e*u*t)+u*u*t*(F('.708')+h*t)<h
assert F('1.225')**2>=F('1.5')
assert (1+e*t)*u/(1-u*t)<2
assert F('1.225')*e+e/2+e*e+2 <6
assert 6+(F('.708')+h*t)*u*340<290
assert 4*(2*290+(h/F('.708'))**2+F(1,4))<2500
assert 2501+5*15 < 2900*(1-F('.1'))
assert F('10.4')/50+F('1.16')>F('.75')
print('Constants checked.')
def cond(e,C,y,sep):
    e,C,y=F(e),F(C),F(y)
    d=(1-2900*e)*y-F(1,4)
    assert d>0 and d*d>C*C*y*e and y<sep
cond('6e-8','15','.251888',F('.25189898'))
cond('5e-8','10.4','.251202',F('.25124312'))
cond('2.6e-8','15','.251232',F('.25124312'))
print('Conditional thresholds verified')
