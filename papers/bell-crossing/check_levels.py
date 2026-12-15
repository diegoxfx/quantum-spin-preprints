"""Rational checks for the product-supermartingale proof in levels.tex."""
from fractions import Fraction as Q
from math import isqrt

def bracket(x):
    n = 10**12
    z = isqrt(x.numerator*n*n//x.denominator)
    assert Q(z,n)**2 <= x < Q(z+1,n)**2
    return Q(z,n), Q(z+1,n)

mu, mu1 = bracket(Q(2,3))
a, a1 = bracket(Q(1,3))
sq, sq1 = bracket(Q(2))
k, b, delta, alpha, beta, M = map(Q, ("1.2",".419",".23","3.4","3.62","7.11"))
J,J1 = bracket(1+k*k)
A,A1 = J-k*mu1,J1-k*mu
assert k*(1-mu)<b<A
t0,t1 = b/A1,b/A
r = Q(".756")
ts = 1-(1-bracket(r)[0])**2
assert t1 < ts
assert J1*(1+(1-bracket(1-t1)[0])**2)/2-k*((mu+Q(1,2))*t0-Q(1,2)) < b
assert J1*(1+r)/2-k*((mu+Q(1,2))*ts-Q(1,2)) < b

def hlow(x):
    return x/bracket(2-x*x)[1]
R = bracket((1+delta)/(1-delta))[1]
cuts = list(map(Q,(".541",".56",".58",".60",".63",".68",".756","1")))
assert (1+r)**2/2-1>cuts[0]
for l,d in zip(cuts,cuts[1:]):
    v = min(r,d)
    u = (1+r)**2/(1+v)-1
    cost = alpha+4/(hlow(u)+hlow(v))**2+beta*((R-hlow(l)/R)/(1+hlow(l)))**2
    assert cost < M
    print("Dual norm bound",float(l),float(d),float(cost))

assert M/beta+((A1-b)/delta)**2<Q("2.47")
s,s1 = a-b,a1-b
ell,ell1 = 2*s1*(k-sq1),2*s*(k-sq)
C,B,z = Q("4.08"),Q("2.47"),Q(".54")
assert B-(M-C)*z*z >= Q("1.586")
assert C*mu*mu-B-s1*s1+ell*mu1 >= 0
assert 0<2*C*mu+ell and (2*C*mu1+ell1)**2<4*Q("1.586")*M
for w in (0,1):
    assert C*(mu**2-w*z*z)+(1+w)*(M*z*z-B)>Q(".7")
assert 2*s1/a < Q(".7") and 2*s1/(a*(1-mu1))<C
assert M*(1-k*k/alpha)>C
assert 4*k*k*(mu1+Q(1,2))**2<alpha*(1+mu)**2

p = Q(".31")
L = 1-2*p
Lmin,Gamma = Q(".37979"),Q(".001316")
assert 1/(1+2*mu1)>Lmin
assert Q(8,3)*L-2*mu*p-2*p*p/L<Gamma
q = Lmin-Gamma/(1+mu)**2
assert 1-p-(1+mu)*q>0
low = q*s*s + ell*(1-p-(1+mu)*q)
assert low > Q(".00945") > Q(".00936") > M*Gamma
print("Verified p < 0.31:",float(low),">",float(M*Gamma))
