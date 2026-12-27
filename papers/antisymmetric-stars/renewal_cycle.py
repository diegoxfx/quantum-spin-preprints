"""Exact algebra for the five-tail cycle, including the physical stopping law.

Only the Python standard library is needed. Run with assertions enabled. The field is
Q(sqrt(5)); equality, arithmetic and signs are exact.
"""
from fractions import Fraction as F
from itertools import combinations as comb, permutations as perm

class K:
    def __init__(self,x=0,y=0):
        if isinstance(x,K): self.a,self.b=x.a,x.b
        else: self.a,self.b=F(x),F(y)
    def __add__(self,z):
        z=K(z)
        return K(self.a+z.a,self.b+z.b)
    __radd__=__add__
    def __mul__(self,z):
        z=K(z)
        return K(self.a*z.a+5*self.b*z.b,self.a*z.b+self.b*z.a)
    __rmul__=__mul__
    def __neg__(self): return K(-self.a,-self.b)
    def __sub__(self,z): return self+(-K(z))
    def __rsub__(self,z): return K(z)-self
    def __truediv__(self,z):
        z=K(z)
        return self*K(z.a,-z.b)*F(1,z.a*z.a-5*z.b*z.b)
    def __rtruediv__(self,z): return K(z)/self
    def __eq__(self,z):
        z=K(z)
        return (self.a,self.b)==(z.a,z.b)
    def sign(self):
        a,b=self.a,self.b
        if not b: return (a>0)-(a<0)
        if b<0: return -(-self).sign()
        return 1 if a>=0 or 5*b*b>a*a else -1
    def __lt__(self,z): return (self-z).sign()<0
    def __gt__(self,z): return (self-z).sign()>0
    def __repr__(self): return f"({self.a}) + ({self.b})*sqrt(5)"

s=K(0,1)
t=1/s
Z=2+s
g=(s-1)/2
h=g*g
q=2*t
T=range(1,6)
def tail(f): return (K(1),)+tuple(K(f(i)) for i in T)
d=tail(lambda i:t)
def A(i,j): return tail(lambda a:g if a in (i,j) else F(1,3))
def B(i): return tail(lambda a:g if i==a else h)
def C(k): return tail(lambda a:g/2 if k==a else F(1,2))
def indicator(S): return tail(lambda a:int(a in S))
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mass(x,y):
    # Compute the event probability directly in the input basis.
    ans=0
    for a,b in comb(range(6),2):
        ans+=d[a]*d[b]*((x[a]/d[a])*(y[b]/d[b])+
                       (x[b]/d[b])*(y[a]/d[a]))/(2*Z)
    return ans
def checksplit(x,parts):
    assert all(w>0 and all(not z<0 for z in y) for w,y in parts)
    assert x==tuple(sum(w*y[j] for w,y in parts) for j in range(6))
def finish(S,x):
    # Last two instruments, on the passive side and on the indicator.
    y=indicator(S)
    assert dot(x,y)==2
    outside=tuple(a if not b.sign() else K(0) for a,b in zip(x,y))
    assert dot(outside,y)==0
    checksplit(x,[(x[i],indicator([i])) for i in S]+[(K(1),outside)])
    for i in S:
        pair=indicator([i])
        miss=tuple(a-b for a,b in zip(y,pair))
        checksplit(y,[(K(1),pair),(K(1),miss)])
        assert dot(pair,miss)==0
    return sum(x[i] for i in S)/Z

assert sum(d[i]*d[j] for i,j in comb(range(6),2))==Z
assert 1/Z==s-2 and mass(d,d)==1 and 0<h<1 and 0<q<1
checksplit(d,[(F(1,10),A(i,j)) for i,j in comb(T,2)])
for i in T:
    assert mass(indicator([i]),indicator([i]))==1/Z
for i,j in perm(T,2):
    L=set(T)-{i,j}
    checksplit(d,[(q/2,B(i)),(q/2,B(j)),(1-q,indicator(L))])
    assert finish(L,A(i,j))==1/Z
    checksplit(A(i,j),[(2*h/3,C(k)) for k in L]+[(1-2*h,indicator([i,j]))])
    assert finish({i,j},B(i))==1/Z
    assert dot(A(i,j),d)==dot(A(i,j),B(i))==2
for i,k in perm(T,2):
    L=set(T)-{i,k}
    opts=[(g/3,(i,j)) for j in L]+[(h/3,S) for S in comb(L,2)]
    checksplit(B(i),[(g,A(i,k))]+[(h*w,indicator(S)) for w,S in opts])
    for _,S in opts: assert finish(S,C(k))==1/Z
    checksplit(C(k),[((1+g)/2,B(i)),((1-g)/2,indicator(L))])
    assert finish(L,A(i,k))==1/Z
    assert dot(B(i),C(k))==dot(C(k),A(i,k))==2
assert 2*h*g*(1+g)/2==h
P,Q,R=mass(A(1,2),B(1)),mass(B(1),C(3)),mass(C(3),A(1,3))
assert (P,Q,R)==((31-13*s)/2,(38*s-81)/4,(11-4*s)/2)
assert 1>q*P>2*h*q*Q>2*h*g*q*R>h*q*P
bound=4+q*(P+2*h*Q+2*h*g*R)/(1-h)
assert bound==(343*s-695)/10 and bound<F(36,5)
wave=(1-2*h)+2*h*(h+g*(1-g)/2)
assert wave==1-h
assert ((1-q)+q*wave/(1-h))/Z==s-2
print("OK: 6 input modes, 10 initial pairs, all 20 ordered choices for each transition.")
print("Optimal announced probability:",1/Z)
print("Mean number of turns at most:",bound)

u=(1-q)+q*2*h*g*(1-g)/(2*(1-h))
assert u==s-2
for j in (2,3):
    for i in range(1,j+1):
        assert mass(indicator(range(1,j+1)),indicator([i]))==j/Z
mean=bound-1+(2+u)/Z
assert mean==(323*s-655)/10 and mean<F(6725,1000)
print("Exact mean with direct notices of failure:",mean)
