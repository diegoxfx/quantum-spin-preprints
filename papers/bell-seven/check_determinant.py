"""Exact arithmetic verification of the 3 by 3 determinant certificate.
Only the Python standard library and squares.json are needed.
"""
from pathlib import Path
from collections import defaultdict
from math import comb, lcm
import json

if not __debug__:
    raise RuntimeError("Assertions are required. Disable Python optimization.")

# Use a radix-64 key for the multidegree. The two final digits
# encode g and the imaginary unit. After each product g^2=1-v^2 and i^2=-1.
names="xychjabdrvgi"
base=64
step={c:base**j for j,c in enumerate(names)}
ig,ii,iv,ir=(step[c] for c in "givr")
def degree(key,t):
    return key//t % base
def clean(q):
    return {k:v for k,v in q.items() if v}
class Poly(dict):
    def __add__(self,other):
        q=self.copy()
        for k,w in poly(other).items():q[k]=q.get(k,0)+w
        return Poly(clean(q))
    __radd__=__add__
    def __neg__(self):return Poly((k,-w) for k,w in self.items())
    def __sub__(self,other):return self+(-other)
    def __rsub__(self,other):return (-self)+other
    def __mul__(self,other):
        if type(other) is int:
            return Poly((k,other*w) for k,w in self.items()) if other else Poly()
        for z in step.values():
            top=max((degree(k,z) for k in self),default=0)
            assert top+max((degree(k,z) for k in other),default=0)+2<base
        v=defaultdict(int)
        for a,b in self.items():
            for c,d in other.items():v[a+c]+=b*d
        q=defaultdict(int)
        for k,w in v.items():
            if degree(k,ii)==2:k-=2*ii;w=-w
            if degree(k,ig)==2:
                k-=2*ig
                q[k+2*iv]-=w
            q[k]+=w
        return Poly(clean(q))
    __rmul__=__mul__
    def __pow__(self,k):
        assert k>=0
        s=poly(1)
        for _ in range(k):s=s*self
        return s
    def bar(self):return Poly((k,-w if degree(k,ii) else w) for k,w in self.items())
def poly(k):
    if type(k) is int:return Poly({0:k}) if k else Poly()
    return k
def sq(z):return z*z.bar()
def outer(a):return [[x*y.bar() for y in a] for x in a]
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
def action(M,u):return [dot(w,u) for w in M]
def minor(A,i,j):
    I=[k for k in range(3) if k!=i]
    J=[k for k in range(3) if k!=j]
    return (-1)**(i+j)*(A[I[0]][J[0]]*A[I[1]][J[1]]-A[I[0]][J[1]]*A[I[1]][J[0]])

def identity():
    x,y,c,h,j,a,b,d,r,v,g,I=[Poly({step[z]:1}) for z in names]
    p=1-r
    # The two twists are represented in the real basis e=(1,0), (0,1).
    n=[c*v+h+I*j,c*g]
    delta=[c*v-h-I*j,c*g]
    S=sum(sq(w) for w in n)
    W=dot([w.bar() for w in n],delta)
    G=x*x+y*y+S
    A=a*a+b*b+d*d
    U=a*y+(b-I*d)*x
    m=sq(U)
    J=g*g*(h*h+j*j)
    l=4+g*g*r
    k=4-g*g*r
    O=[[l,0,0],[0,l,-2*r*g*v],[0,0,k]]
    f=[U,-a*n[0],-a*n[1]]
    f2=[poly(0),x*v,x*g]
    eta=[-y,n[0],n[1]]
    D=[U,a*delta[0],a*delta[1]]
    X=outer(action(O,f))
    Y=outer(action(O,f2))
    Z=outer(action(O,eta))
    K=[[dot(u,w) for w in O] for u in O]
    # M is sixteen times the homogeneous matrix before the rank-one correction.
    M=[[16*G*A*int(i==j)-r*(X[i][j]+A*Y[i][j])
        -p*A*(x*x*K[i][j]+Z[i][j]) for j in range(3)] for i in range(3)]
    adj=[[minor(M,j,i) for j in range(3)] for i in range(3)]
    det=dot(M[0],[row[0] for row in adj])
    gram=dot([w.bar() for w in D],action(adj,D))
    rhs=r*g*g*(l*k)**2*x**4*A**2*(m*(16*G-p*l*l*x*x)+J*(16*a*a*G-p*l*l*x*x*A))
    P=g*g*x*x*det+64*G*gram-rhs
    P0=A*(y*y+S)*sq(a*W-y*U)
    residual=P-4**7*p*G*A*P0
    assert all(degree(q,ig)==degree(q,ii)==0 and degree(q,ir)>0 for q in residual)
    return residual,4**7*r*G*A

def posdef(z,n):
    # Exact symmetric fraction-free elimination. The successive pivots are
    # the leading principal minors. Sylvester's criterion applies.
    m=[[0]*n for _ in range(n)]
    at=0
    for i in range(n):
        for j in range(i,n):
            m[i][j]=m[j][i]=z[at]
            at+=1
    assert at==len(z)
    prev=1
    for k in range(n):
        piv=m[k][k]
        assert piv>0
        for i in range(k+1,n):
            for j in range(i,n):
                s=m[i][j]*piv-m[i][k]*m[k][j]
                t,rem=divmod(s,prev)
                assert rem==0
                m[i][j]=m[j][i]=t
        prev=piv

def product_sparse(x,y):
    q=defaultdict(int)
    for a,b in x.items():
        for c,d in y.items():q[a+c]+=b*d
    return q
def parsebasis(M):
    for block in M:
        z=[]
        for tag,row in block:
            assert type(tag) is int and tag in (0,1,2)
            q=defaultdict(int)
            for s,w in row:
                assert type(w) is int and len(s)==5 and all(c in names[:8] for c in s)
                assert sum(c in names[:5] for c in s)==3
                q[sum(step[c] for c in s)]+=w
            z.append((tag,clean(q)))
        assert z
        yield z
def read_grams():
    root=Path(__file__).resolve().parent
    obj=json.loads((root/'squares.json').read_text(encoding='ascii'))
    bases=[list(parsebasis(m)) for m in obj["bases"]]
    used=set()
    denom=lcm(*(26*d for _,_,_,d,_ in obj['grams']))
    coeff={}
    blocks=pivots=0
    for i,j,k,den,z in obj['grams']:
        assert all(type(val) is int for val in [i,j,k,den])
        assert 0<=i<=7 and 0<=j<=12 and (i,j) not in used and den>0
        assert 0<=k<len(bases) and all(type(val) is int for val in z)
        used.add((i,j))
        at=0
        groups=[defaultdict(int) for _ in range(3)]
        for b in bases[k]:
            n=len(b);count=n*(n+1)//2
            posdef(z[at:at+count],n)
            blocks+=1;pivots+=n
            for l,(f,q) in enumerate(b):
                for u,(h,y) in enumerate(b[l:],l):
                    assert (f+h)%2==0 and (j==12 or f+h==0)
                    G=groups[(f+h)//2]
                    value=z[at]*(1 if l==u else 2)
                    for power,weight in product_sparse(q,y).items():
                        G[power]+=value*weight
                    at+=1
        assert at==len(z)
        for slot in range(3 if j==12 else 1):
            factor=(denom//den,denom//(2*den),7*(denom//(13*den)))[slot]
            coeff[i,j+slot]={k:v*factor for k,v in clean(groups[slot]).items()}
    assert used=={(i,j) for i in range(8) for j in range(13)}
    print("Exact PSD checks:",blocks,"positive definite blocks,",pivots,"pivots.")
    return denom,coeff

def from_bernstein(coeff,n,index):
    # Replace one Bernstein index by the power-basis index of equal degree.
    # Entries are full polynomials in the eight spatial variables.
    out={}
    for (i,j),vals in coeff.items():
        k=(i,j)[index]
        for t in range(k,n+1):
            f=comb(n,k)*comb(n-k,t-k)*(-1)**(t-k)
            q=out.setdefault((t,j) if not index else (i,t),defaultdict(int))
            for key,w in vals.items():q[key]+=f*w
    return {k:clean(v) for k,v in out.items()}
def run():
    denom,Z=read_grams()
    D=from_bernstein(from_bernstein(Z,7,0),14,1)
    R=Poly({key+i*ir+j*iv:w for (i,j),a in D.items() for key,w in a.items()})
    assert len(R)>0
    residual,factor=identity()
    assert factor*R==denom*residual
    print("120 Bernstein coefficients, 104 Gram certificates.")
    print("Verified determinant identity exactly,",len(R),"nonzero coefficients in the power basis.")
if __name__=="__main__":run()
