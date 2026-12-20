"""Certificate for the four-move diagonal game. Python >=3.10 and SymPy."""
import sympy as sy
from math import isqrt, comb
if not __debug__: raise RuntimeError("Run without -O")
# Closed outward-rounded intervals in units of 10^-60.
S = 10**60
class I:
    def __init__(self, lo, hi=None):
        self.lo, self.hi = (lo*S,lo*S) if hi is None else (lo,hi)
        assert type(self.lo)==type(self.hi)==int and self.lo<=self.hi
    def __add__(self,b):
        b=iv(b)
        return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,b):return self+-b
    def __rsub__(self,b):return b+-self
    def __mul__(self,b):
        b=iv(b)
        v=[a*c for a in (self.lo,self.hi) for c in (b.lo,b.hi)]
        return I(min(v)//S,-((-max(v))//S))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=iv(b)
        assert b.lo*b.hi>0
        return self*I((S*S)//b.hi,-((-S*S)//b.lo))
    def __rtruediv__(self,b):return iv(b)/self
    def __pow__(self,n):
        assert n>=0
        a=I(1)
        for _ in range(n):a=a*self
        return a
    def __abs__(self):return max(abs(self.lo),abs(self.hi)) # in units of 10^-60
    def sqrt(self):
        return I(isqrt(S*self.lo),1+isqrt(S*self.hi))
    def __repr__(self):return str((self.lo/S,self.hi/S)) # display only
def iv(x):
    return x if isinstance(x,I) else I(x)
def dec(s):
    a,b=s.split('.')
    assert len(b)<=60
    n=int(a+b)*10**(60-len(b))
    return I(n,n)
def inside(a,x,b):assert dec(a).hi<x.lo<=x.hi<dec(b).lo,(a,x,b)
def zero(x):assert x.lo<=0<=x.hi
K,L,t,h,p,B,H=sy.symbols('K L t h p B H')
A=-L*p**2+(t+B-L)*p-H
F=4*p**2*(L-B)*(H-(t-L)*p)-A**2
disc=sy.discriminant(F,p)
D=sy.exquo(disc,-256*B**2*H**3*(L-B)**2)
D1=sy.expand(D.subs({H:t*h,B:(1-t)*(1-K+h)}))
G=1-L-t*h-(1-t)*(K-h)
P=sy.expand(4*t*(1-t)*h*(K-h)-G**2)
C=36*K*L**2-18*K*L+9*K+16*(L-1)**3
assert sy.expand(256*D1.subs({t:sy.S.Half,h:K/2})+(K-2)*(K+4*L-2)*C)==0
J=D1.diff(t)*P.diff(h)-D1.diff(h)*P.diff(t)
eq=[C,D1,P,J]
var=[K,L,t,h]
def func(expr,vs=var):return sy.lambdify(vs,expr,modules="math",cse=True)
# Existence and uniqueness by contraction.
c=list(map(dec,[
    '0.6768116928628157613996877149747784037278',
    '0.3334537939518621722289958398931210675400',
    '0.2840322924959171479954393510723737160039',
    '0.1220658260956205690827854636682593573373']))
R=S//10**26
box=[I(x.lo-R,x.hi+R) for x in c]
jac=func(sy.Matrix(eq).jacobian(var).tolist())
jc=[list(map(iv,row)) for row in jac(*c)]
M=sy.Matrix([[(x.lo+x.hi)//2 for x in row] for row in jc]).inv()*S
M=[[I(int(sy.floor(x*S)),int(sy.ceiling(x*S))) for x in row] for row in M.tolist()]
f=func(eq)(*c)
der=jac(*box)
ix=range(4)
eta=max(abs(sum(M[i][k]*f[k] for k in ix)) for i in ix)
rho=max(sum(abs(int(i==j)-sum(M[i][k]*der[k][j] for k in ix)) for j in ix) for i in ix)
assert rho<S and eta*S+rho*R<R*S
print("Contraction",rho/S,"displacement",eta/S)
R2=S//10**38
assert eta*S+rho*R2<R2*S and R2<=R
k,l,x,y=[I(z.lo-R2,z.hi+R2) for z in c]
assert (3*l-1).lo>0 and (1-l).lo>0 and k.lo>0 and (1-k).lo>0
inside('1.34371928076654010585',k+2*l,'1.34371928076654010586')
half=I(1)/2
def tangent(expr,a,b):
    u,v=func([expr.diff(t),expr.diff(h)])(k,l,a,b)
    return -u/v
m=tangent(P,x,y)
n=tangent(D1,half,k/2)
print("Slopes",m,n)
# Polynomials in t with interval coefficients, lowest degree first.
def add(a,b):return [(a[i] if i<len(a) else I(0))+(b[i] if i<len(b) else I(0)) for i in range(max(len(a),len(b)))]
def times(a,b):
    out=[I(0)]*(len(a)+len(b)-1)
    for i,r in enumerate(a):
        for j,s in enumerate(b):out[i+j]+=r*s
    return out
def subst(expr,u,v):
    terms=sy.Poly(expr,t,h).terms()
    co=func([a for _,a in terms],[K,L])(k,l)
    out=[I(0)]
    for ((i,j),_),a in zip(terms,co):
        w=[iv(a)]
        for _ in range(i):w=times(w,u)
        for _ in range(j):w=times(w,v)
        out=add(out,w)
    return out
def divide(a,r): # divide by t-r. The paper proves exact cancellation.
    q=a[1:]
    for i in range(len(q)-2,-1,-1):q[i]+=r*q[i+1]
    zero(a[0]+r*q[0])
    return q
def positive(a,start,end,depth=0):
    # Coefficients of (1+z)^d a((start+end*z)/(1+z)).
    d=len(a)-1
    w=[I(0)]*(d+1)
    for i,c0 in enumerate(a):
        for j in range(i+1):
            v=c0*comb(i,j)*start**(i-j)*end**j
            for r in range(d-i+1):w[j+r]+=v*comb(d-i,r)
    if all(v.lo>0 for v in w):return 1
    assert depth<12,(start,end,w)
    mid=(start+end)/2
    return positive(a,start,mid,depth+1)+positive(a,mid,end,depth+1)
u=[I(0),I(1)]
v1=[I(0),2*y/x-m,(m*x-y)/x**2]
v2=[(k-n)/2,n]
cut=dec('0.41')
for low,v,a,b,r0 in [(True,v1,I(0),cut,x),(False,v2,cut,half,half)]:
    def at(expr):return subst(expr,u,v)
    def verify(poly,aa=a,bb=b,roots=()):
        for r in roots:poly=divide(poly,r)
        return positive(poly,aa,bb)
    counts=[verify(v,roots=[I(0)] if low else []),verify(at(K-h)),
            verify(at(L-t*(1-h))),verify(at(L-(1-t)*(1-K+h)))]
    if low:counts.append(verify(at(-G),a,dec('0.01')))
    counts.append(verify(at(P),dec('0.01') if low else a,b,[x,x] if low else []))
    counts.append(verify(at(D1),roots=([I(0)] if low else [])+[r0,r0]))
    other=subst(D1,[I(1),I(-1)],add([k],[-a0 for a0 in v]))
    counts.append(verify(other,roots=[] if low else [half,half]))
    print("Subintervals per inequality",counts)
# Attainment. Common root of F and its derivative by Euclidean remainders.
def rem(a,b):
    w=a[:]
    for j in range(len(a)-len(b),-1,-1):
        ratio=w[j+len(b)-1]/b[-1]
        for i,c0 in enumerate(b):w[i+j]-=ratio*c0
        zero(w.pop())
    return w
coeff=func(list(reversed(sy.Poly(F,p).all_coeffs())),[L,t,H,B])
branches=[]
for low,i,j in [(True,x,y),(False,half,k/2)]:
    b=(1-i)*(1-k+j)
    poly=coeff(l,i,i*j,b)
    derivative=[r*poly[r] for r in range(1,5)]
    r2=rem(poly,derivative)
    r1=rem(derivative,r2)
    pr=-r1[0]/r1[1]
    assert (pr-j).lo>0
    z=(-l*pr**2+(i+b-l)*pr-i*j)/(2*pr*(l-b))
    theta=1/(1+z)
    u1,u2=i*theta/pr,(1-i)*z/(pr+z)
    if low:
        assert func(G)(k,l,i,j).lo>0
        q=(i*j/(1-l)).sqrt()
        inside("0.228",q,"0.229")
        v1,v2=i/q,(1-i)/(1-q)
    else:v1,v2=u2,u1
    weight=(v1-v2)/(v1-v2+u2-u1)
    scale=1/(weight*u1+(1-weight)*v1)
    if low:
        inside("0.310",pr,"0.311")
        inside("0.351",theta,"0.352")
        inside("0.521",weight,"0.522")
        inside("1.309",scale,"1.310")
    else:
        inside("0.761",pr,"0.762")
        inside("0.200",theta,"0.201")
        inside("0.499",weight,"0.501")
        inside("3.627",scale,"3.628")
    print("p, theta, weight, scale",pr,theta,weight,scale)
    # Redundant checks from branch data.
    zero(weight*scale*u1+(1-weight)*scale*v1-1)
    zero(weight*scale*u2+(1-weight)*scale*v2-1)
    zero(pr*u1/theta-i)
    zero((1-pr+pr/(1-theta))*u2-(1-i))
    payu=scale*(pr*u1+u2)
    payv=scale*(q*v1+(1-q)*v2) if low else scale*(v1+pr*v2)
    pay=weight*payu+(1-weight)*payv
    zero(pay-k-scale*l)
    branches.append((scale,pay))
(a,pay_a),(b,pay_b)=branches
w=(b-2)/(b-a)
pay=w*pay_a+(1-w)*pay_b
inside('1.34371928076654010585',pay,'1.34371928076654010586')
print("Certified. 1.34371928076654010585 < K+2L < 1.34371928076654010586")
