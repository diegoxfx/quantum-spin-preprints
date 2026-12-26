"""Exact sparse expansion at the equality point. Decimal output is diagnostic only.
Digits 0,...,6 are the shifted real coordinates, digit 7 is n, and digit 8 is i.
Products reduce n^2 and i^2 first. In the second stage digit 7 represents n-1.
"""
if not __debug__: raise RuntimeError("Run without -O")
from fractions import Fraction as Q
from collections import defaultdict
from math import gcd
def shift(i):return 1<<(5*i)
U=shift(7);I=shift(8)
class Poly:
    def __init__(self,d,q=1):
        self.d={a:b for a,b in d.items() if b};self.q=q
    def __add__(a,b):
        b=poly(b);g=gcd(a.q,b.q);ak=b.q//g;bk=a.q//g
        d=defaultdict(int)
        for e,v in a.d.items():d[e]+=v*ak
        for e,v in b.d.items():d[e]+=v*bk
        return Poly(d,a.q*ak)
    __radd__=__add__
    def __neg__(a):return Poly({e:-v for e,v in a.d.items()},a.q)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return b+(-a)
    def __mul__(a,b):
        b=poly(b);d=defaultdict(int)
        for e,v in a.d.items():
            for f,w in b.d.items():
                assert all(((e>>h)&31)+((f>>h)&31)<30 for h in range(0,35,5))
                m=e+f;p=v*w
                if m>=2*I:m-=2*I;p=-p
                if (m//U)%32>=2:
                    m-=2*U
                    for j in range(3):d[m+2*shift(j)]+=p
                d[m]+=p
        return Poly(d,a.q*b.q)
    __rmul__=__mul__
    def __pow__(a,j):
        if j==0:return poly(1)
        if j==1:return a
        if j==2:return a*a
        return (a**(j//2))**2*(a if j%2 else 1)
    def __truediv__(a,j):return a*Q(1,j)
    def conj(a):return Poly({e:(-v if e>=I else v) for e,v in a.d.items()},a.q)
    def re(a):
        assert max(a.d,default=0)<I
        return a
def poly(a):return a if isinstance(a,Poly) else Poly({0:a.numerator},a.denominator)
def sq(a):return (a*a.conj()).re()
t,x,y,dr,di,mr,mi,n,i=[Poly({shift(j):1}) for j in range(9)]

def formula(w,p,gamma,dt,mx,my,retain=False):
    zeta=c+(2*c+(c-1)/c)*w;assert p*p<=1-zeta*zeta
    D=1+w*(1+1/c)
    d=dt*t+dr+i*di;m=mx*x+mr+i*(my*y+mi);q=m*m-d*d
    T=n+c*t;A=T+s*x;C=T-s*x;F=A*C;J=c*n+t-i*s*y
    L=(1-zeta)*(n+t)**2/2+(1+zeta)*(n-t)**2/2+p*(x*x+y*y)
    E=sq(1-s*t*d+(c*x+i*y)*m+s*s*q/4)
    W=(sq(2*(m+d)+s*J.conj()*q)+sq(2*(m-d)-s*J*q))/16
    Z=s*s*sq(q)/16
    if retain:W+=(sq(m+d)*sq(A*(m+d)+c*J.conj()*(m-d))+sq(m-d)*sq(c*J*(m+d)+C*(m-d)))/64
    V2=F*L*(E+W+Z*(1+s)**2/4)
    r=n-t
    P=F*(sq(1+k*(x+i*y)*m+s*r*d/2)+k*k*(sq(m)+sq(d))/2)
    db=T*d+s*x*m;mb=T*m+s*x*d
    # X- = kl [[1,x-iy],[0,r]], X+ = [[k²mb,k²mb(x-iy)-r(l²+kl db)],[-k²+kl db, (-k²+kl db)(x-iy)-l²r mb]]
    x0=k*mb;x1=k*mb*(x-i*y)-r*(l+s*db/2)
    y0=-k+s*db/2;y1=y0*(x-i*y)-l*r*mb
    K0=k*l*(1+x*x+y*y)+sq(x0)+sq(x1)
    K1=k*l*r*r+sq(y0)+sq(y1)
    Kx=k*l*r*(x-i*y)+x0*y0.conj()+x1*y1.conj()
    Q0=(w/c)**2*((k*K0-l*K1)**2+s*s*sq(Kx))
    R=D-w*P-w/c*(K0+K1)
    return (V2-R*R-gamma*Q0).re()
def extract(f):
    d=defaultdict(int)
    a=f.d.get(U,0)
    for m,v in f.d.items():
        if m==U:
            d[0]+=a;d[2*U]-=Q(a,2)
            for j in range(3):d[2*shift(j)]+=Q(a,2)
        elif m>=U:
            d[m-U]+=v;d[m]+=v
        else:d[m]+=v
    return {tuple((m//shift(j))%32 for j in range(8)):Q(v,f.q) for m,v in d.items() if v}
def expand(e):return [j for j,p in enumerate(e) for _ in range(p)]
def simplebounds(d,z=Q(1,32),R=Q(1,3),show=False):
    radii=[z,z,z,R+Q(13,10)*z,R,R+Q(5,4)*z,R+Q(11,5)*z,z*z/2]
    A=[Q(0)]*7;B=[Q(0)]*7
    per=defaultdict(lambda:[Q(0)]*7)
    for e,v in d.items():
        L=expand(e);cnt=len(L)+e[-1]
        assert cnt>=2
        if cnt==2 and len(L)==2 and L[0]==L[1]:
            A[L[0]]+=v
            continue
        if all(p%2==0 for p in e[:-1]) and v>=0:continue
        L=[j for j in L if j<7]+[7,7]*e[-1]
        L.sort(key=lambda j:[22,64,25,150,200,200,200,30][j],reverse=True)
        a,b=L[:2];rho=abs(v)/2**e[-1]
        for j in L[2:]:rho*=radii[j] if j!=7 else z
        def add(j,val):
            for l in ([0,1,2] if j==7 else [j]):B[l]+=val;per[cnt][l]+=val
        scale=[Q(2),Q(6),Q(2),Q(6),Q(7),Q(8),Q(6),Q(2)]
        add(a,rho*scale[a]/(2*scale[b]));add(b,rho*scale[b]/(2*scale[a]))
    if show:
        print('n',len(d))
        for name,a in [('diag',A),('cost',B),('diff',[x-y for x,y in zip(A,B)]),*sorted(per.items())]:
            print(name,[round(float(v),6) for v in a])
    return [x-y for x,y in zip(A,B)]
