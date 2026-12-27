"""Four-graph arcs certificate. Python 3 and SymPy, with assertions enabled."""
from math import comb, isqrt
from fractions import Fraction as Q
import sympy as s
assert __debug__
r=s.Rational
z,t=s.symbols('z t')
m=r(69,100)
def f(t):
    return r(2,5)-r(3,20)*t+r(11,10)*t**2-r(383,500)*t**3
def positive(p,x,a=0,b=1,div=1):
    p=s.Poly(p,x,domain=s.QQ)
    n=p.degree()
    assert (p.eval(a)>0 and p.eval(b)>0)
    data=[]
    for j in range(div):
        left=a+(b-a)*r(j,div)
        q=p.shift(left)
        terms=[q.nth(i)*((b-a)*r(1,div))**i/comb(n,i) for i in range(n+1)]
        data.extend(sum(terms[i]*comb(u,i) for i in range(u+1)) for u in range(n+1))
    assert min(data)>0,(min(data),data.index(min(data)),n)
    print(n,div,float(min(data)))
d=z*((4-z)/3)**3
g=t*f(t)
positive(g.diff(t),t)
positive(1-g,t)
positive(s.cancel((z-d*f(d))/z),z,0,r(2,5),4)
positive(54*z*(1-d*f(d)/2)**2-(2+z)**3,z,r(2,5),1,16)
positive(s.cancel((1-(1-m*g)**4-4*m**4*t)/t),t,0,r(9,10),8)
positive(s.cancel((f(t)-f(1))/(1-t)),t,r(9,10),1)
gamma=f(1)/(4*m**3)
assert (1-r(84,100)*gamma)**4 < 1-r(84,100)
assert 4*m**4 < r(907,1000)
m,gamma=map(Q,(m,gamma))
def lower(x,n):
    u=(x.numerator*10**(9*n))//x.denominator
    for _ in range({2:1,4:2}[n]): u=isqrt(u)
    return Q(u,10**9)
checks=[]
for i in range(8400,9070):
    a,b=Q(i,10000),Q(i+1,10000)
    x=lower(1-b,4)
    K=max(0,1-x-gamma*a)
    coef=16*m*m-6*lower(a,2)-lower(4*a**3,4)
    assert coef>0
    checks.append(8*m*m-(4*m+1+x*x)*lower(a,2)+2*K*coef)
print('boxes',len(checks),'maximum',float(max(checks)))
assert max(checks)<-Q(3,1000)
