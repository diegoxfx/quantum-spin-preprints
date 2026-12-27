"""Four-graph profile certificate. Python 3 and SymPy, with assertions enabled."""
import sympy as s
from math import comb,isqrt
from fractions import Fraction as Q
assert __debug__
z,y,v,t=s.symbols('z y v t')
r=s.Rational
m=r(77,100)
def h(t):
    return (75+631*t-828*t*t+304*t**3)/100
def l(t):return (t-r(42,100))**2
def f(t):return r(2,5)-r(3,20)*t+r(11,10)*t**2-r(383,500)*t**3
def verify(expr,box):
    poly=s.Poly(s.expand(expr),*(x for x,a,b in box),domain=s.QQ)
    for i,(x,a,b) in enumerate(box):
        if (a,b)!=(0,1):
            poly=s.Poly(poly.as_expr().subs(x,a+(b-a)*x),*poly.gens,domain=s.QQ)
    deg=poly.degree_list()
    dims=len(deg)
    data=dict(poly.terms())
    from itertools import product
    ix=list(product(*(range(d+1) for d in deg)))
    for axis,n in enumerate(deg):
        data={u:sum(data.get(u[:axis]+(i,)+u[axis+1:],0)*r(comb(u[axis],i),comb(n,i)) for i in range(u[axis]+1)) for u in ix}
    den=s.ilcm(*(s.denom(a) for a in data.values()))
    coeff={k:int(x*den) for k,x in data.items()}
    def check(c,depth):
        if min(c.values())>=0:return 1
        assert depth<45,(min(c.values()),deg,depth)
        for u,x in c.items():
            if x<0 and all(i in (0,n) for i,n in zip(u,deg)):raise ValueError(('negative',deg,u,depth))
        axis=depth%dims
        n=deg[axis]
        left,right={},{}
        for u in ix:
            if u[axis]:continue
            keys=[u[:axis]+(i,)+u[axis+1:] for i in range(n+1)]
            a=[c[k] for k in keys]
            for j in range(n+1):
                left[keys[j]]=a[0]<<(n-j)
                right[keys[n-j]]=a[-1]<<(n-j)
                a=[a[i]+a[i+1] for i in range(len(a)-1)]
        return check(left,depth+1)+check(right,depth+1)
    print(deg,check(coeff,0))
a=h(t)+(1-v)*l(t)
box=[(t,0,1),(v,0,1)]
verify(3*a+4*t*a.diff(t)-r(1,100),box)
verify(1-m**4*t*a-r(1,100),box)
verify(h(t)-l(t)-r(1,100),[(t,0,1)])
verify(h(t)-r(2001,1000),[(t,r(32,100),r(845,1000))])
verify(f(t)-r(584,1000),[(t,r(845,1000),1)])
d=z*((4-z)/3)**3
P=(1-v*m*(4-z)/3*(1-y))**3*(1-v*m*z*(1+4*y**3-3*y))
G=s.cancel((1-P)/v)-m**4*d*(h(d)+(1-v)*l(d))
verify(G,[(z,0,4),(y,r(707,1000),1),(v,0,1)])
assert 4*m**4<r(1407,1000)
assert (r(2001,4000)**2-r(49*51,10000))*r(1407,1000)<r(1,2000)
assert m**4*r(32,100)<r(113,1000)
assert (1-r(51,100)*4*r(113,1000))**4*27/64>r(14,100)
assert r(14,100)*(4*r(748,1000)-2-r(14,100))>r(113,1000)
m=Q(m)
def lower(x,n):
    a=(x.numerator*10**(10*n))//x.denominator
    for _ in range({2:1,4:2}[n]):a=isqrt(a)
    return Q(a,10**10)
def sums(H,n):
    return lower(1-Q(49,100)*H,n)+lower(1-Q(51,100)*H,n)
assert 2-sums(Q(9,10),4)<Q(9,10)*Q(584,1000)/(4*m**3)
def cover(a,b,c,d,depth=0):
    # t in [a,b], H in [c,d]
    d=min(d,4*m**4*b)
    if c>d:return 1
    u=lower(a,2)
    S=lower((1-Q(49,100)*d)*(1-Q(51,100)*d),2)
    k1=2-sums(d,4)-c*Q(584,1000)/(4*m**3)
    lmin=(a-Q(42,100))**2
    # Lower Taylor bound at a, h''(t) >= -17
    hp=(631-1656*a+912*a*a)/100
    hh=h(a)+min(0,hp)*(b-a)-9*(b-a)**2
    k2=(1-S-c/4*(hh+lmin*max(0,1-d/(4*m**4*a))))/(2*S)
    k=min(k1,k2)
    if k<0:return 1
    coef=16*m*m-12*m*m*u-c/m # t^(1/4) <= 1
    assert coef>=0
    B=4*m*m+4*(m-m*m*u)**2-2*m*m*u*sums(d,2)+2*k*coef-c
    if B<-Q(1,1000):return 1
    assert depth<40, (float(a),float(c),float(B),float(k),depth)
    if b-a>(d-c)/3:
        x=(a+b)/2
        return cover(a,x,c,d,depth+1)+cover(x,b,c,d,depth+1)
    x=(c+d)/2
    return cover(a,b,c,x,depth+1)+cover(a,b,x,d,depth+1)
print('boxes',cover(Q(845,1000),Q(1),Q(9,10),Q(1407,1000)))
