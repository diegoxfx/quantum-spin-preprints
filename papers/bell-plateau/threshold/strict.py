"""Rational obstruction to a supporting functional. Python 3.10+, SymPy."""
from math import comb
import sympy as s

if not __debug__:
    raise RuntimeError("Run with checks enabled.")

m=s.symbols('m',real=True)
Z=s.diag(1,-1)
I=s.eye(2)
prod=s.kronecker_product
L=prod(Z,I,I)+prod(I,Z,I)
R=prod(I,I,Z)
h=s.Matrix([m,1])
z=Z*h
f=s.Matrix([1,-m])
g=-Z*f
def columns(sign):
    blocks=[]
    for A in [I[:,0],I[:,1]]:
        B=sign*Z*A
        V=prod(A,z,f)+prod(h,B,g)
        Db=prod(prod(A,z)+prod(z,B),h)/2
        De=prod(prod(A,h)+prod(h,B),z)/2
        blocks.append((V,Db,De))
    return [s.Matrix.hstack(*x) for x in zip(*blocks)]

def bernstein(p,lo,hi):
    # Express p(lo+(hi-lo)*m) in the Bernstein basis on [0,1].
    P=s.Poly(p,m,domain=s.QQ)
    a=s.Poly(P.as_expr().subs(m,lo+(hi-lo)*m),m,domain=s.QQ)
    n=a.degree()
    return [sum(a.nth(i)*comb(j,i)/comb(n,i) for i in range(j+1)) for j in range(n+1)]

def prove(lo,hi,params):
    dg,db,dn,a,y,v,x,w=map(s.Rational,params.split())
    G=s.Matrix([[a,s.I*y],[-s.I*y,(1+y*y)/a]])
    N=s.diag(v,1/v)
    assert G.det()==N.det()==1 and a>0 and v>0
    for sign in [1,-1]:
        V,B,E=columns(sign)
        T=V+(x+s.I*w)*B+(-x+s.I*w)*E
        Q=(T.H*prod(G,G,N)*T).applyfunc(lambda a: s.expand(a).as_real_imag()[0])
        Dg=V.T*L*V
        Db=V.T*(B-E)+(B-E).T*V
        C=V.T*V
        for j in range(2):
            Dn=V.T*R*V+Z[j,j]*C
            D=(dg*Dg+db*Db+dn*Dn+N[j,j]*Q-C).applyfunc(s.expand)
            assert D==D.T
            p=bernstein(-D[0,0],lo,hi)
            q=bernstein(D.det(),lo,hi)
            print('sector, index, minimum controls:', sign,j,float(min(p)),float(min(q)))
            assert min(p)>0 and min(q)>0

if __name__=='__main__':
    prove(s.Rational(207,100),s.Rational(1041,500),
          '-4.84885446 4.38739780 .36491022 1.63547965 .56991492 .67807365 .70889911 .61257590')
    P=m**4-m**3-2*m**2-m+1
    assert P.subs(m,s.Rational(207,100))<0<P.subs(m,s.Rational(1041,500))
    for sign in [1,-1]:
        V,B,E=columns(sign)
        D=V.T*(B-E)+(B-E).T*V-V.T*L*V
        assert s.expand(D.det()-32*m**(2+sign)*P)==0
        assert s.expand(D[0,0]+(4*m*(2*m**3+2*m**2-1) if sign==1 else 4*(2*m**2-m)))==0
    print('All exact checks passed.')
