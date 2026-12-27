"""Exact certificate for the three-site chain inequality. Python >=3.10 and python-flint.
Run without -O. Polynomials are over the integers. No data files.
"""
if not __debug__:
    raise RuntimeError("Enable assertions to run this certificate.")
from flint import fmpz_mpoly_ctx, fmpz_mat, ctx
from fractions import Fraction as Q
ctx.threads=1
R=fmpz_mpoly_ctx.get(tuple('abcuvz'))
a,b,c,u,v,z=R.gens()
o=R.constant(1)
A,B,C=o-a*a,o-b*b,o-c*c
E=(1+u*u)*(1+v*v)
r=a*b*c
pairs=[(B,[-u*v,c*u,-a*v,a*c]),(A,[0,0,-u-b*z*v,c*(-u*v+b*z)]),
       (A*B,[0,0,-v,c]),(C,[0,v+b*z*u,0,a*(-u*v+b*z)]),
       (B*C,[0,u,0,a]),(A*C,[0,0,0,-u*v+b*z])]
def rev(p):
    # z times the conjugate on the unit circle
    return R.from_dict({(*e[:5],1-e[5]):q for e,q in (p+o-o).terms()})
M=[[sum(l*f[i]*rev(f[j]) for l,f in pairs) for j in range(4)] for i in range(4)]
S=E*(1-r*r)-A*B*C
H=[[S*z*int(i==j)-(1-r*r)*M[i][j] for j in range(4)] for i in range(4)]
J=[[S*z*r*(-1,1,1,-1)[i]*int(i+j==3) for j in range(4)] for i in range(4)]
T=[h+j for h,j in zip(H,J)]+[j+list(col) for j,col in zip(J,zip(*H))]
def integer_center(h,sign,scale=14):
    value=Q(0)
    for (i,j,k,m,n,t),q in h.terms():
        value+=Q(int(q)*sign**int(t+1),2**int(i+j+k+m))
    value*=2**scale
    assert value.denominator==1
    return int(value)
def determinant(T):
    # Laplace expansion over all column subsets of the first i rows
    n=len(T)
    q={0:o}
    for row in T:
        y={}
        for mask,delta in q.items():
            for j,w in enumerate(row):
                if not w or (mask>>j)&1:
                    continue
                mi=mask|(1<<j)
                val=delta*w
                if (mask>>j).bit_count()&1:
                    val=-val
                if mi in y:
                    y[mi].iadd(val)
                else:
                    y[mi]=val
        q=y
    return q[(1<<n)-1]
def polynomial():
    s=determinant(T)
    for sign in (-1,1):
        M=[[integer_center(h,sign) for h in row] for row in T]
        assert all(M[i][j]==M[j][i] for i in range(8) for j in range(8))
        minors=[int(fmpz_mat([row[:j] for row in M[:j]]).det()) for j in range(1,9)]
        assert min(minors)>0
        assert minors[-1]==integer_center(s,sign,14*8)*sign
        print("center", sign, minors,flush=True)
    s,t=divmod(s,(1-r*r)**4)
    assert not t
    assert len(s)==170879 and tuple(map(int,s.degrees()))==(16,20,16,16,16,14)
    print("after division",len(s),s.degrees(),flush=True)
    return {e:int(q) for e,q in s.terms()}
def change(d,eta):
    # u = b*x/v for eta=1 and u=b*x*v for eta=-1.
    # The variable v in the new polynomial represents the old v squared.
    D={}
    for (aa,bb,cc,i,j,t),val in d.items():
        if t<8:
            continue
        assert aa%2==cc%2==(bb+i)%2==(j-i)%2==0
        e=(aa//2,(bb+i)//2,cc//2,i,(8 if eta==1 else 0)+(j-eta*i)//2,t-8)
        assert e not in D and min(e)>=0
        D[e]=val
    da,db,dc,*_=map(int,R.from_dict(D).degrees())
    assert (da,db,dc)==(8,16,8)
    h=R.from_dict({(da-i,db-j,dc-k,r,s,z):val for (i,j,k,r,s,z),val in D.items()})
    h=h.compose(a+1,b+1,c+1,u,v,z)
    # Cleared Chebyshev polynomials for Re(z)=eta/(1+w).
    n=int(h.degrees()[5])
    assert n==6
    T=[o,eta*o]
    for _ in range(1,n):
        T.append(2*eta*T[-1]-(1+z)**2*T[-2])
    D=[{} for _ in range(n+1)]
    for e,x in h.terms():
        D[e[5]][e[:5]+(0,)]=x
    return sum(R.from_dict(D[j])*T[j]*(1+z)**(n-j)*(1 if j==0 else 2) for j in range(n+1))
def check(g,eta,lower):
    m=int(g.degrees()[3])
    assert m==16
    # x=1/(1+y) or x=1+y, with denominators cleared
    if lower:
        g=R.from_dict({e[:3]+(m-e[3],)+e[4:]:q for e,q in g.terms()})
    h=g.compose(a,b,c,u+1,v,z)
    print("sector",eta,lower,len(h),flush=True)
    assert min(h.coeffs())>0
    counts={(1,True):1194270,(1,False):961725,(-1,True):1221694,(-1,False):979768}
    assert len(h)==counts[eta,lower]
    # At x=1, y=0 and w=0 the polynomial is still positive in the interior
    assert h.subs({3:0,5:0})
if __name__=='__main__':
    d=polynomial()
    assert all(d.get((*e[:5],16-e[5]))==q for e,q in d.items())
    for eta in (1,-1):
        g=change(d,eta)
        for lower in (True,False):
            check(g,eta,lower)
    print("OK")
