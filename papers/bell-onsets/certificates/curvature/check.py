"""Certified balanced tangent lift at the algebraic endpoint."""
from pathlib import Path
from itertools import product
from functools import reduce
import sys
import numpy as np
from flint import acb,arb,arb_mat,ctx
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'main'))
from algebra import certify
from higher import difference,coeffs
ctx.prec=280

def arr(x):return np.array(x,dtype=object)
def eye(d):return arr([[arb(int(i==j))for i in range(d)]for j in range(d)])
def inv(A):return arr(arb_mat(A.tolist()).inv().tolist())
def kron(*x):return reduce(np.kron,x)
def re(A):return arr([v.real for v in A.flat]).reshape(A.shape)
def conj(A):return arr([acb(v).conjugate() for v in A.flat]).reshape(A.shape)
def proj(x):return np.outer(x,conj(x))
def csolve(A,b):
    a,c=A[0]; d,e=A[1]
    det=a*e-c*d
    assert abs(det)>0
    return arr([e*b[0]-c*b[1],a*b[1]-d*b[0]])/det

r=certify()
m,v,y,a,t,p0,q0,ig,jb,kn,*rays=r
n=1+m*m
h,f,z,g=arr([[m,1],[1,-m],[m,-1],[-1,-m]])/n.sqrt()
s=2*m/n
I=eye(2)
Z=arr([[1,0],[0,-1]])
Dp=arr([h,f,z,g]).T
Dm=arr([h,f,-z,-g]).T
a0,a1,a2,a3,a4,a5,a6=rays
U=arr([[a0,a1,0,0,0,0,a2,1],[0,0,a3,a4,a5,a6,0,0]])
V=arr([kron(u,z,f)+kron(h,sign*Z@u,g)for sign in [1,-1]for u in I]).T*n
Mj=arr(difference(r,m).tolist())

triples=[(i,j,l)for i,j,l in product(range(2),range(2),range(4))]
def survives(i,j,l,k,o,t):
    return ((l!=0 or t==0 or i==1) and (t!=0 or l==0 or k==1)
        and (l!=2 or t==2 or j==1) and (t!=2 or l==2 or o==1))
pairs=[pair for pair in product(range(16),repeat=2) if survives(*triples[pair[0]],*triples[pair[1]])]
left,right=np.asarray(pairs).T
sym=left<=right
skew=left<right
assert (sum(sym),sum(skew))==(92,76)
def obs(Y):return np.concatenate((Y[0,0,sym],Y[1,1,sym],Y[0,1,skew]))
def act(l,t,u,ind):return 0 if l==ind and t!=ind else u+1
def unpack(i,j,l,k,o,t):
    return [act(l,t,i,0),act(l,t,j,2),l,act(t,l,k,0),act(t,l,o,2),t]
ri,rj,rl,rk,ro,rt=np.asarray([unpack(*triples[l],*triples[k])for l,k in pairs]).T
central=[i for i,(u,v1,l) in enumerate(triples) if (l!=0 or u==1) and (l!=2 or v1==1)]
ci=np.asarray([[pairs.index((i,j)) for j in central]for i in central])
def center(Y):return Y[:,:,ci].transpose(0,2,1,3).reshape(24,24)
def moments(A,C,D,B):
    return re(B[:,:,None]*(A[ri,rk]*C[rj,ro]*D[rl,rt]))
def pair(w,p,q,d,e=None):
    L=proj(p); R=proj(q)
    H=proj(d) if e is None else np.outer(d,conj(e))+np.outer(e,conj(d))
    T=kron(L,R,H)
    return re(proj(w)[:,:,None]*T[left,right])

def gram(a,t):return arr([[a,acb(0,t)],[acb(0,-t),(1+t*t)/a]])
def gram3(a,b,c,G):
    S=arr([a,b,c]).T
    return conj(S).T@G@S
def atom():
    G=gram(a,t); N=gram(v,y)
    b=acb(p0,q0); e=acb(-p0,q0)
    A=h-b*f; C=z-e*g
    al=((conj(A)@G@A).real/(h@G@h).real).sqrt()
    dl=((conj(C)@G@C).real/(z@G@z).real).sqrt()
    D=arr([al*h,f+b*h,dl*z,g+e*z]).T
    return moments(gram3(A/al,f,h,G),gram3(C/dl,g,z,G),conj(D).T@N@D,N)
def flat_deriv():
    A=arr([h,f,h]).T; C=arr([z,g,z]).T
    dA=arr([-jb*f,0*f,0*h]).T
    dC=arr([jb*g,0*g,0*z]).T
    dD=arr([0*h,jb*h,0*z,-jb*z]).T
    def term(B,E,x):return B.T@(x*Z)@B+B.T@E+E.T@B
    M=[A.T@A,C.T@C,Dp.T@Dp,I]
    dM=[term(A,dA,ig),term(C,dC,ig),term(Dp,dD,kn),kn*Z]
    return moments(*M),sum(moments(*(M[:i]+[dM[i]]+M[i+1:])) for i in range(4))
E0,dE=flat_deriv()
Id=moments(eye(3),eye(3),eye(4),I)
R0=2*Id-E0
R1=E0-dE-atom()
W0=arr([kron([f,h][i],[g,z][j],Dp[:,l]) for i,j,l in [triples[k]for k in central]]).T
J=kron(I,W0.T@V/2)
H=U@J.T@center(R1)@inv(center(R0)+J@J.T)
def tiny(A):assert all(abs(v)<arb('1e-27') for v in A.flat)
tiny(J.T@center(R1)@J-Mj)
# Two independent compressed rows and a fixed real two-plane transverse
# to both null witnesses, used for the complete central-positivity result.
assert abs(a0*a6-a1*a5)>0
plane=arr([kron(I[0],kron(I[1],I[1],d)[central]) for d in Dp]).T
assert abs(arb_mat((U@J.T@plane).tolist()).det())>0
print('central identities consistent')

def lift(v):
    P=arr([f,h])@(v[:2]+v[2:])/(2*n*s)
    Q=-arr([g,z])@Z@(v[:2]-v[2:])/(2*n*s)
    assert abs(P[1])>0 and abs(Q[1])>0
    return P/P[1],Q/Q[1],Q[1]*h+P[1]*z

def chol(A):
    l=A[0,0].sqrt(); m=A[1,0]/l
    assert l>0 and A[1,1]>m*m
    return arr([[l,0],[m,(A[1,1]-m*m).sqrt()]])
def decomposition(M=Mj):
    A=M[:4,:4]; B=M[:4,4:]; D=M[4:,4:]
    L=chol(A[:2,:2]); R=chol(A[2:,2:])
    F=inv(L)@B[:2,2:]@inv(R).T
    Q=F@F.T
    t=Q.trace()
    disc=((Q[0,0]-Q[1,1])**2+4*Q[0,1]**2).sqrt()
    assert t>disc>0 and abs(Q[0,1])>0
    for r1 in (1,-1):
        lam=((t+r1*disc)/2).sqrt()
        u=arr([Q[0,1],lam**2-Q[0,0]])
        u=u/(2*(u@u)).sqrt()
        v=F.T@u/lam
        for sign in (1,-1):
            yield arr([1,acb(0,sign*lam)]),np.r_[L@u,acb(0,-sign)*(R@v)]
    E=D+B@inv(A)@B
    assert E[0,0]>0 and E[2,2]>0
    for k in [0,2]:
        yield arr([0,1]),E[:,k]/E[k,k].sqrt()
def one(w,x):
    pp,qq,Y=lift(x)
    return pair(w,pp,qq,Dp.T@Y)
Q1=sum(one(w,x)for w,x in decomposition())
tiny(J.T@center(Q1)@J-Mj)
print('six lifts consistent')
def generic(row):
    vals=[arb(v)/10**8 for v in row]
    w=arr([vals[0],acb(0,vals[1])])
    p,q,zeta=arr([acb(u,v)for u,v in zip(vals[2:8],vals[8:14])]).reshape(3,2)
    def psi(d):return kron(w,kron(p,q,d)[central])
    d=Dm.T@zeta
    K=U@J.T@arr([psi(y)for y in Dp]).T
    X=csolve(K,H@psi(d))
    return obs(pair(w,p,q,d)),obs(pair(w,p,q,Dp.T@X,d))

def special(row):
    a,b,c,d,e,f,g,h,i,j=[arb(v)/10 for v in row]
    w=arr([a,acb(0,b)])
    K=U@kron(w[:,None],eye(4))
    vec=arr([0,acb(c,e),0,acb(d,f)])
    vec[::2]=csolve(K[:,::2],-K@vec)
    p,q,Y=lift(vec)
    zeta=arr([acb(g,i),acb(h,j)])
    ds=Dm.T@zeta
    dp=Dp.T@Y
    # Signed exchange, followed by the conjugation average in pair().
    other=pair(Z@w,-Z@q,-Z@p,dp[[2,3,0,1]]*arr([1,-1,1,-1]))
    T=(pair(w,p,q,dp)+other)/2
    return obs(pair(w,p,q,ds)),obs(pair(w,p,q,dp,ds)),T,re(proj(kron(w,vec))).ravel()

def read(name,n,d):
    rows=[[int(y) for y in line.split()]for line in (here/name).read_text().splitlines()]
    assert len(rows)==n and all(len(row)==d for row in rows)
    return rows
def check():
    retained=[row[0] for row in read('selection.txt',402,1)]
    idx,rows=retained[:100],retained[100:]
    assert len(set(idx))==100 and min(idx)>=0 and max(idx)<118
    assert len(set(rows))==302 and min(rows)>=0 and max(rows)<520
    A,B=map(np.column_stack,zip(*(generic(v) for v in read('rays.txt',118,14))))
    C,D,T,G=zip(*(special(v) for v in read('special.txt',84,10)))
    # Positive special projectors span the eleven compressed face directions.
    ix=[72,50,3,63,29,83,2,12,59,56,8]
    iy=[0,36,2,6,5,37,38,18,54,9,63]
    minor=arb_mat(np.column_stack(G)[iy][:,ix].tolist())
    assert abs(minor.det())>0
    print('Face minor',minor.det())
    C,D,T=np.column_stack(C),np.column_stack(D),sum(T)
    big=np.block([[A,np.zeros((260,184),dtype=object)],[B,A[:,idx],D]])
    rho=arb('1e-2')
    Z0=Mj-rho*(J.T@center(T)@J)
    Q0=sum(one(w,x)for w,x in decomposition(Z0))
    tiny(J.T@center(Q0)@J-Z0)
    tiny(U@Z0)
    rhs1=np.r_[obs(R0),obs(R1-Q1)]
    rhs2=np.r_[obs(R0),obs(R1-rho*T-Q0)]
    rhs=np.column_stack((rhs1,rhs2))
    lhs=arb_mat(big[rows].tolist())
    # Independent Neumann test. The midpoint inverse is used only as a seed.
    P=arb_mat([[float(v) for v in row] for row in np.linalg.inv(np.asarray(big[rows],float))])
    error=arb_mat(eye(302).tolist())-P*lhs
    defects=[sum(abs(v) for v in row) for row in error.tolist()]
    assert all(x<arb('0.01') for x in defects)
    print('302 x 302 certified. Neumann defect upper bound',max(x.upper() for x in defects))
    sol=lhs.solve(arb_mat(rhs[rows].tolist()),algorithm='precond')
    for col in range(2):
        alpha=[sol[i,col] for i in range(118)]
        print('Smallest coefficient',col,min(alpha))
        assert all(x>arb('0.00003') for x in alpha)
    tiny(big@arr(sol.tolist())-rhs)
    assert all(abs(sol[i,1])<40000 for i in range(218,302))
check()
def contact_cost():
    D=arr([kron(u,z,h)+kron(z,sign*Z@u,h)-kron(u,h,z)-kron(h,sign*Z@u,z)
           for sign in [1,-1]for u in I]).T*n/2
    C=kron(I,V.T@V)
    # Four filters in label, A, C, D order. The second coefficient of
    # diag(1+rt,1/(1+rt)) is diag(0,r^2).
    r0=[kn,ig,ig,kn]
    F=kron(I,V); G=jb*kron(I,D)
    def trm(p):
        return kron(*(I if i not in p else (r0[i]*Z if p.count(i)==1 else arr([[0,0],[0,r0[i]**2]])) for i in range(4)))
    L1=sum(trm([i]) for i in range(4))
    L2=sum(trm([i,j]) for i in range(4)for j in range(i,4))
    E2=G.T@G+G.T@L1@F+F.T@L1@G+F.T@L2@F
    Dg=kron(I,V.T@(kron(Z,I,I)+kron(I,Z,I))@V)
    # first derivative at m0 via degree-four Bernstein coefficients on [m0,m0+1]
    a,b,*_=coeffs(r,m,m+1)
    M1=arr(((b-a)*4).tolist())
    sch=H@center(R0)@H.T
    coeff_1=(U@M1@U.T).trace()
    flat=(U@E2@U.T).trace()
    quadratic=flat+sch.trace()
    norm=(U@C@U.T).trace()
    motion=U@Dg@U.T
    assert abs(motion[0,0])>0
    assert coeff_1>0 and flat>0 and sch.trace()>0 and norm>0
    ans=coeff_1**2/(16*quadratic*norm)
    assert arb('0.00413928565318957128329207648913288141026817') < ans < arb('0.00413928565318957128329207648913288141026818')
    print('Dg',motion)
    print('M1, E2, Schur, norm',coeff_1,flat,sch.trace(),norm)
    print('u',coeff_1/(2*quadratic),'coefficient',ans)
contact_cost()
