"""Four-graph product certificate. Python 3 and SymPy, with assertions enabled."""
from math import comb
import sympy as s
assert __debug__
z,b,y,t,h=s.symbols("z b y t h")
m=s.Rational(748,1000)
root=s.sqrt(2)
p=(1-(4-z)*m/3*(1-y))**3*(1-z*m*(1+4*y**3-3*y))
F=s.expand(1-p-s.Rational(2001,1000)*m**4*z*((4-z)/3)**3)
for w,k0 in [(1-t,t*h),(1-t*h,t),(1+3*t,h)]:
    P=s.Poly(F.subs(y,root/2+(1-root/2)*b).subs({z:w,b:k0}),t,h,extension=root)
    n,k=P.degree_list()
    data=[(x/comb(n,i)/comb(k,j),i,j) for (i,j),x in P.terms()]
    values=[(s.expand(sum(x*comb(r,i)*comb(u,j) for x,i,j in data)),r,u)
            for r in range(n+1) for u in range(k+1)]
    for c,r,u in values:
        if (r,u)==(n,k) and n==10:
            assert c==0
            continue
        x=c.coeff(root)
        y0=c-x*root-s.Rational(1,1000)
        assert x.is_Rational and y0.is_Rational
        assert (y0>=0 and x>=0 and y0+x>0 or
                y0>0 and x<0 and y0**2>2*x**2 or
                y0<0 and x>0 and 2*x**2>y0**2)
    print(n,k,len(values),'coefficients',sum(c==0 for c,r,u in values),'zeros')
assert 4*m**4<s.Rational(63,50)
assert (s.Rational(2001,4000)**2-s.Rational(49*51,10000))*s.Rational(63,50)<s.Rational(1,2000)
