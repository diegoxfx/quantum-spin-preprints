"""Numerical checks of the operator metric for six fixed three-qubit examples."""
import numpy as np
from numpy.linalg import eigh,eigvalsh,norm,solve
rng=np.random.default_rng(1783384)
def adj(x): return x.conj().T
def f(x,g):
    e,v=eigh(x)
    return (v*g(e))@adj(v)
def pw(x,a): return f(x,lambda z:z**a)
def rand(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    x=x+adj(x)
    return x/norm(x,2)
def gibbs(k):
    x=f(k,np.exp)
    return x/np.trace(x)
def ptr(x):return np.einsum('abcb->ac',x.reshape(4,2,4,2))
def apply(x,k):
    z=x.reshape(2,2,2,2)
    ey=np.eye(2)
    if k==0:return x-np.kron(ey,np.einsum('abac->bc',z))/2
    return x-np.kron(np.einsum('abcb->ac',z),ey)/2
I=np.eye(2)
op=np.eye(16).reshape(16,4,4)
basis=[]
for S in range(4):
    columns=[]
    for x in op:
        for i in range(2):
            if S>>i&1:x=apply(x,i)
        columns.append(np.kron(x,I).ravel())
    basis.append(np.array(columns).T)
def check(r):
    eps=.04
    b=7
    delta=.08
    h=np.kron(rand(4),I)*eps/2
    k=np.kron(I,rand(4))*eps/2
    rho=gibbs(h+k)
    sigma=gibbs(h if r==1 else k)
    # r=1: A={0,1}, B empty, C={2}.
    # r=2: A={0}, B={1}, C={2}.
    la=[(b*eps)**(2*i) for i in (2,1)]
    F=np.kron(f(sigma,np.log),np.eye(8))-np.kron(np.eye(8),f(rho,np.log).T)
    def jet(x):
        M=np.kron(pw(sigma,x),pw(rho,1-x).T)
        w=1-delta*x*x
        a=-2*delta*x/w
        da=-2*delta/w-a*a
        J=np.vstack([basis[0],np.sqrt(la[0]*w)*basis[1],np.sqrt(la[1]*w)*basis[2],np.sqrt(la[0]*la[1])*w*basis[3]])
        m=np.kron(np.eye(4),M)
        n=np.kron(np.diag([0,1,1,2]),np.eye(64))
        A=np.kron(np.eye(4),F)+a*n
        g=adj(J)@m@J
        gp=adj(J)@m@A@J
        gpp=adj(J)@m@((A@A+da*n)@J)
        curv=gpp-gp@solve(g,gp)
        residual=A@J-J@solve(g,gp)
        assert norm(curv-adj(residual)@m@residual-da*adj(J)@m@n@J)<1e-12
        return g,gp,gpp,curv
    t=0.442
    G,Gp,Gpp,C=jet(t)
    step=.0003
    gl=jet(t-step)[0]
    gr=jet(t+step)[0]
    assert norm(Gp-(gr-gl)/(2*step))<1e-8
    assert norm(Gpp-(gr+gl-2*G)/step**2)<1e-7
    E=(b*eps)**(2*r)
    assert eigvalsh(C-2*E*G)[-1]<0
    R=np.kron(np.eye(4),ptr(rho).T)
    L=np.kron(ptr(sigma),np.eye(4))
    assert eigvalsh(jet(0)[0]-R)[0]>-1e-12
    assert eigvalsh(jet(1)[0]-L)[0]>-1e-12
    geod=pw(R,.5)@pw(pw(R,-.5)@L@pw(R,-.5),t)@pw(R,.5)
    assert eigvalsh(np.exp(E*t*(1-t))*G-geod)[0]>-1e-12
    print(r,'curvature maximum',eigvalsh(C)[-1],'geodesic slack',eigvalsh(np.exp(E*t*(1-t))*G-geod)[0])
for _ in range(3):
    for r in [1,2]:check(r)
