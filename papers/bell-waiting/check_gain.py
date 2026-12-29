"""Exact bivariate certificate for a finite LOCC protocol."""
from math import comb
import sympy as s
from sympy.polys.fields import field
from sympy.polys.domains import QQ

def check(v):
    if isinstance(v,s.MatrixBase):
        for z in v:
            check(z)
    else:
        assert s.cancel(s.expand(v))==0,v

def terms(a,b,k,lam):
    c=(k+1/k)/2
    F=(c-a)/(1-a*a); H=(c+a)/(1-a*a)
    Xp=lam*(1/(1+b)+1/(k*(1-a)))/4
    Xm=lam*(1/(1-b)+1/(k*(1+a)))/4
    Yp=lam*(1/(1+a)+k/(1-b))/4
    Ym=lam*(1/(1-a)+k/(1+b))/4
    return c,F,H,Xp,Xm,Yp,Ym

def identities():
    a,b,l=s.symbols('a b l',real=True)
    k=l*l
    c,F,H,Xp,Xm,Yp,Ym=terms(a,b,k,1)
    I=s.eye(2);L=s.diag(a,b);E=s.Matrix([[0,1],[-1,0]])
    J=I.col_join(s.zeros(2))
    U=L.col_join(s.diag(s.sqrt(1-a*a),s.sqrt(1-b*b)))
    P=s.Matrix([[1,1,0,0],[0,0,1,1],[-1,1,0,0],[0,0,-1,1]])/s.sqrt(2)
    def effect(R,t):
        T=I.row_join(R)*J.row_join(U).inv()
        W=I+(R-L)*(I-L**2).inv()*(R-L).T
        check(T*J-I);check(T*U-R);check(T*T.T-W)
        B=s.diag(l,1/l)*E*R
        check(B*B.T-t*I)
        M=I.row_join(-R)*P
        return M.T*W.adjugate()*M/(4*t)
    R=s.Matrix([[0,l],[-1/l,0]])
    check((effect(R,1)+effect(-R,1))/2-s.diag(Xp,Xm,Yp,Ym))
    for sig,tau in [(1,1),(-1,1),(-1,-1)]:
        off=(1/k-k)/4
        T=s.Matrix([[(c+sig)/2,off],[off,(c-sig)/2]])/(1+tau*b)
        v=F if sig==1 else H
        check(effect(s.diag(sig*k,tau),k)-s.diag(T,v if tau==1 else 0,v if tau==-1 else 0))

def solve(a,b,r,lam,u):
    c,F,H,Xp,Xm,Yp,Ym=terms(a,b,r,lam)
    n=(1-Ym)/H
    p=(1+b)*(1-Xp-u)
    m=(1-Yp-F*p)/H
    v=m/(1+b)+n/(1-b);p0=p/(1+b)
    P=1-Xp-((c+1)*p0+(c-1)*v)/2
    D=1-Xm-((c-1)*p0+(c+1)*v)/2
    M=(r-1/r)*(p0+v)/4
    return [p,m,n,P,D,M,P*D-M*M,p+m+n+lam]

def coeff(P):
    n=max(i for i,j in P)
    m=max(2*i+j for i,j in P)
    M=[[0]*(m+1) for _ in range(n+1)]
    for (i,j),a in P.items():
        assert a.denominator==1
        scalar=int(a)*9**i*50**(n-i)*2**(m-j)
        for h in range(n-i+1):
            t=scalar*comb(n-i,h)
            for k in range(m-2*i-j+1):
                M[i+h][j+k]+=t*comb(m-2*i-j,k)
    assert n<=19 and m<=52
    return M

def verify(z):
    num,den=coeff(z.numer),coeff(z.denom)
    sign=1 if den[-1][0]>0 else -1
    for t in (num,den):
        assert sign*t[-1][0]>0
        assert all(sign*v>=0 for row in t for v in row)

def certificate():
    K,a,x=field("a x",QQ)
    z=(1-2*x)/(1-x)
    c=(1+x)/2
    lam=QQ(3,2)*z
    D=2*(1-x*x)-((1-x*x)/2+c)*lam
    u=D/2-z/5
    t=1-x*x-QQ(21,25)*z
    r=1-c*a*a
    b=a*x
    X=solve(a,b,r,lam,u*a*a)
    Y=solve(a,b,1/r,0,t*a*a)
    for items in (X,Y):
        for j in (0,1,2,3,4,6):
            verify(items[j])
    q=(X[-1]+Y[-1])/(8*(r+1/r))-(1-a*(a-b)/(1+a))/4-a*a*(1-2*x)**2/2000
    verify(q)


def example():
    a=s.Rational(1,10)
    b=s.S.Zero
    r=s.Rational(497,500)
    tot=s.S.Zero
    for k,raw in zip((r,1/r), ((2049,900,1895,15000),(9978,835,8999,0))):
        p,m,n,lam=[s.Rational(x,10000) for x in raw]
        tot+=p+m+n+lam
        c,F,H,Xp,Xm,Yp,Ym=terms(a,b,k,lam)
        P=1-Xp-((c+1)*p+(c-1)*(m+n))/2
        D=1-Xm-((c-1)*p+(c+1)*(m+n))/2
        M=(k-1/k)*(p+m+n)/4
        assert min(P,D,P*D-M*M,1-Yp-F*p-H*m,1-Ym-H*n)>=0
    assert tot/(8*(r+1/r)) == s.Rational(2463629,9940180)>s.Rational(109,440)

if __name__=="__main__":
    identities()
    example()
    certificate()
    print("OK. Branch effects, isolated example and 13 exact rational signs.")
