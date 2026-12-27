"""Checks the two balanced separable completions with integer interval arithmetic."""
from pathlib import Path
from itertools import product
from math import isqrt
from functools import reduce
import numpy as np
from certify_diagonal import Box,box,S,F,isolate,blocks

here=Path(__file__).resolve().parent
def arr(x):return np.array(x,dtype=object)
def eye(n):return arr([[box(int(i==j)) for i in range(n)] for j in range(n)])
def zeros(r,c):return np.full((r,c),box(0),dtype=object)
def sqrt(a):
    assert a.l>0
    return Box(isqrt(a.l*S),isqrt(a.h*S)+1)
def kron(*xs):return reduce(np.kron,xs)

class Cx:
    def __init__(self,a,b=0):
        self.r,self.i=box(a),box(b)
    def __neg__(self):return Cx(-self.r,-self.i)
    def __add__(self,x):
        x=cx(x)
        return Cx(self.r+x.r,self.i+x.i)
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        x=cx(x)
        return Cx(self.r*x.r-self.i*x.i,self.i*x.r+self.r*x.i)
    __rmul__=__mul__
    def conjugate(self):return Cx(self.r,-self.i)
    def __truediv__(self,x):
        x=cx(x)
        y=self*x.conjugate()
        norm=x.r*x.r+x.i*x.i
        return Cx(y.r/norm,y.i/norm)

def cx(x):return x if isinstance(x,Cx) else Cx(x)
def complexify(A):return arr([cx(x) for x in A.flat]).reshape(A.shape)
def real(A):return arr([cx(x).r for x in A.flat]).reshape(A.shape)
def solve2(A,b):
    (a,c),(d,e)=A
    det=a*e-c*d
    return arr([(b[0]*e-c*b[1])/det,(a*b[1]-d*b[0])/det])

def inverse(A):
    # Midpoint eliminates in binary64 only to propose a preconditioner.
    P=np.linalg.inv(np.array([[(x.l+x.h)/(2*S) for x in row] for row in A]))
    P=arr([[box(F(float(x))) for x in row] for row in P])
    n=len(A)
    defect=eye(n)-P@A
    d=max(sum(x.mag() for x in r) for r in defect)
    assert 100*d<S
    return P,defect,d

def solve(A,b):
    P,E,d=inverse(A)
    y=P@b
    # Two more Neumann terms. Remaining error <= ||y|| d^3/(1-d).
    radius=max(x.mag() for x in y.flat)*d**3//(S*S*(S-d))+1
    x=y+E@(y+E@y)
    return x+Box(-radius,radius)

z0=isolate()
m,v,a,t,p0,q0,ig,jb,kn=z0[:9]
n=1+m*m
h,f,z,g=arr([[m,box(1)],[box(1),-m],[m,box(-1)],[box(-1),-m]])/sqrt(n)
s=2*m/n
I=eye(2)
Z=arr([[box(1),box(0)],[box(0),box(-1)]])
Dp=arr([h,f,z,g]).T
Dm=arr([h,f,-z,-g]).T
M=blocks(*z0[:9])
triples=list(product(range(2),range(2),range(4)))
def survives(i,j,l,k,o,t):
    return ((l!=0 or t==0 or i==1) and (t!=0 or l==0 or k==1)
        and (l!=2 or t==2 or j==1) and (t!=2 or l==2 or o==1))
pairs=[(l,r) for l,r in product(range(16),repeat=2) if l<=r and survives(*triples[l],*triples[r])]
left,right=np.asarray(pairs).T
def act(l,t,u,ind):return 0 if l==ind and t!=ind else u+1
def unpack(i,j,l,k,o,t):
    return [act(l,t,i,0),act(l,t,j,2),l,act(t,l,k,0),act(t,l,o,2),t]
ri,rj,rl,rk,ro,rt=np.asarray([unpack(*triples[l],*triples[k])for l,k in pairs]).T
central=[i for i,(u,v1,l) in enumerate(triples) if (l!=0 or u==1) and (l!=2 or v1==1)]
ci=np.asarray([[pairs.index(tuple(sorted((i,j)))) for j in central]for i in central])
def center(Y):return Y[ci]
def moments(A,C,D):return real(A[ri,rk]*C[rj,ro]*D[rl,rt])
def gram3(a,b,c,G):
    S=arr([a,b,c]).T
    return S.conj().T@G@S
def atom():
    G=arr([[cx(a),Cx(0,t)],[Cx(0,-t),cx((1+t*t)/a)]])
    N=complexify(arr([[v,box(0)],[box(0),1/v]]))
    b=Cx(p0,q0);e=-b.conjugate()
    hh,ff,zz,gg=map(complexify,(h,f,z,g))
    A=hh-ff*b;C=zz-gg*e
    al=cx(sqrt((A.conj()@G@A).r/(hh@G@hh).r))
    dl=cx(sqrt((C.conj()@G@C).r/(zz@G@zz).r))
    D=arr([hh*al,ff+hh*b,zz*dl,gg+zz*e]).T
    return moments(gram3(A/al,ff,hh,G),gram3(C/dl,gg,zz,G),D.conj().T@N@D)
def flat_deriv():
    A=arr([h,f,h]).T; C=arr([z,g,z]).T
    dA=arr([f*(-jb),0*f,0*h]).T
    dC=arr([g*jb,0*g,0*z]).T
    dD=arr([0*h,h*jb,0*z,z*(-jb)]).T
    def term(B,E,x):return B.T@(Z*x)@B+B.T@E+E.T@B
    M=[A.T@A,C.T@C,Dp.T@Dp]
    dM=[term(A,dA,ig),term(C,dC,ig),term(Dp,dD,kn)]
    return moments(*M),sum(moments(*(M[:i]+[dM[i]]+M[i+1:])) for i in range(3))
E0,dE=flat_deriv()
R0=2*moments(eye(3),eye(3),eye(4))-E0
V=arr([kron(u,z,f)+kron(h,sign*Z@u,g) for sign in [1,-1]for u in I]).T*n
W0=arr([kron([f,h][i],[g,z][j],Dp[:,l]) for i,j,l in [triples[k]for k in central]]).T
J=W0.T@V/2
def setup(l):
 global U,R1,H
 U=zeros(2,4)
 for j,(d,b,c) in enumerate(M[2*l:2*l+2]):
    U[j,2*j:2*j+2]=[-b/d,box(1)]
 R1=E0-dE-E0*(kn*(-1)**l)-atom()*(v if l==0 else 1/v)
 H=solve(center(R0)+J@J.T,center(R1)@J@U.T).T
def col(x,y):
    return real(x[left]*y[right].conj())

def generic(p,q,u):
    D=complexify(Dp)
    vec=lambda d:kron(p,q,d)
    minus=vec(complexify(Dm).T@u)
    K=complexify(U@J.T)@arr([vec(d)[central] for d in D]).T
    X=solve2(K,complexify(H)@minus[central])
    plus=vec(D.T@X)
    return col(minus,minus),col(plus,minus)+col(minus,plus)

def special(x,w):
    vp=complexify(arr([box(1),-U[0,0]]))*x[0]
    vm=complexify(arr([box(1),-U[1,2]]))*x[1]
    P=(complexify(arr([f,h]))@(vp+vm))/cx(2*n*s)
    Q=-(complexify(arr([g,z])@Z)@(vp-vm))/cx(2*n*s)
    Y=complexify(h)*Q[1]+complexify(z)*P[1]
    p=P/P[1]
    q=Q/Q[1]
    plus=kron(p,q,complexify(Dp).T@Y)
    minus=kron(p,q,complexify(Dm).T@w)
    gap=complexify(J.T)@plus[central]-np.r_[vp,vm]
    assert max(max(y.r.mag(),y.i.mag()) for y in gap)<S//10**30
    return col(plus,minus)+col(minus,plus),col(plus,plus)

def read(name,l,rows,cols):
    values=[list(map(int,line.split())) for line in (here/(name+str(l)+'.txt')).read_text().splitlines()]
    assert len(values)==rows and all(len(row)==cols for row in values)
    if cols==1:return [row[0] for row in values]
    return [arr([Cx(F(x,100),F(y,100)) for x,y in zip(a[:cols//2],a[cols//2:])]).reshape(-1,2) for a in values]

def check(l):
    setup(l)
    A,B=map(np.column_stack,zip(*(generic(*row) for row in read('grid',l,48,12))))
    D,T=map(np.column_stack,zip(*(special(*row) for row in read('mixed',l,21,8))))
    ix=read('index',l,141,1)
    mi,rows=ix[:36],ix[36:]
    assert len(set(mi))==36 and 0<=min(mi)<=max(mi)<48
    assert len(set(rows))==105 and 0<=min(rows)<=max(rows)<184
    big=np.block([[A,zeros(92,57)],[B,A[:,mi],D[:,:18],T[:,18:]]])
    rhs=np.r_[R0,R1-T[:,:18].sum(1)*box(F(1,10**6))]
    sol=solve(big[rows],rhs[rows])
    assert all(x.l>S//20000 for x in sol[:48])
    assert all(x.mag()<30*S for x in sol[84:102])
    assert all(x.l>10*S for x in sol[102:])
    assert all(x.mag()<S//10**8 for x in big@sol-rhs)
    print('Label',l,'certified, minimum generic weight above',min(x.l for x in sol[:48])/S)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    check(0)
    check(1)
