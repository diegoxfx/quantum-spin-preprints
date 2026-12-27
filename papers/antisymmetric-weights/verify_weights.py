"""Reproduction tests for the antisymmetric one-copy results. These tests
supplement the proofs. They are not a substitute for the inequalities.
Uses Python 3.10+, NumPy, and the standard library. No files are written.
"""
from fractions import Fraction as Rat
from itertools import combinations
import math
import numpy as np

rng = np.random.default_rng(901347)
adj = lambda a:a.conj().T
def rand(m,n): return rng.standard_normal((m,n))+1j*rng.standard_normal((m,n))
def gram(a): return adj(a)@a
def assert_equal(a,b,tol=2e-9):
    assert np.allclose(a,b,rtol=tol,atol=tol),(a,b)
def area(E):
    i,j=np.triu_indices(E.shape[0],1)
    k,l=np.triu_indices(E.shape[1],1)
    return E[np.ix_(i,k)]*E[np.ix_(j,l)]-E[np.ix_(i,l)]*E[np.ix_(j,k)]

J=np.diag([1,-1,1,1,-1,1])[:,::-1]
def spectral(T):
    return np.linalg.eigvalsh((T+J@T.conj()@J)/2)[-2:].sum()

def planes():
    Z=rand(6,6)
    T=Z@adj(Z)/np.linalg.norm(Z)**2
    cap=spectral(T)
    R=np.linalg.qr(rand(12,4))[0]
    A=np.zeros((6,6),complex)
    residual=np.eye(4,dtype=complex)
    for K in np.split(R,6):
        E=gram(K)
        A+=area(E)
        residual-=np.linalg.det(K@adj(K))*adj(K)@np.linalg.solve(K@adj(K),K)
    assert np.linalg.eigvalsh(residual)[-1] <= np.trace(residual).real/2+1e-10
    assert np.trace(T@A).real <= cap+1e-10
    # Theta-real orthonormal basis.
    I=np.eye(6)
    F=np.column_stack([v for i in range(3) for v in
                       ((I[:,i]+J[:,i])/np.sqrt(2),1j*(I[:,i]-J[:,i])/np.sqrt(2))])
    assert_equal(F,J@F.conj())
    _,U=np.linalg.eigh((adj(F)@T@F).real)
    w=F@(U[:,-1]+1j*U[:,-2])/np.sqrt(2)
    assert_equal(w.T@J@w,0)
    L=np.outer(w,w.conj())
    assert_equal(np.trace(T@(L+J@L.conj()@J)),cap)

def barrier(x,y,eta=.015):
    def H(x,y):
        X=x[:,None]+x[None,:]+x[:,None]-x.sum()
        Y=y[:,None]-y[None,:]
        return (np.maximum(0,X)*np.maximum(0,Y)).sum(axis=1)
    def D(x):
        gap=(1-eta)*x[:,None]-x[None,:]
        np.fill_diagonal(gap,1)
        return np.maximum(0,(3-2*eta)*x-x.sum())*(gap.min(axis=1)>0)
    return np.maximum(H(x,y)+H(y,x),eta**2/4*D(x)*D(y)).sum()

def check_barrier():
    for n in range(3,9):
        X=np.eye(n)
        for i,j in combinations(range(n),2):
            assert_equal(barrier(X[i],X[j]),0.)
            assert_equal(barrier(X[i]+X[j],X[i]+X[j]),0.)
        for _ in range(256):
            x,y,z=rng.dirichlet(np.full(n,.3),size=3)
            t=rng.uniform()
            assert barrier(t*x+(1-t)*z,y)<=t*barrier(x,y)+(1-t)*barrier(z,y)+1e-10
        x=np.full(n,1.92/(n-1))
        x[0]=1
        assert barrier(x,x)>0

def triples(a,b,c):
    L=math.hypot(a,b)
    d=np.array([math.sqrt(L),a/math.sqrt(L),b/math.sqrt(L)]) if c<=a*b/L else np.sqrt([a*b/c,a*c/b,b*c/a])
    assert min(d[0]*d[1]-a,d[0]*d[2]-b,d[1]*d[2]-c)>=-1e-12
    h=d*d
    w=h.sum()/2-h
    assert min(w)>=-1e-12
    assert_equal(w.sum()-w,h)
    assert_equal((d.prod()/d-[c,b,a])*w,0.)
    g=2*(d[0]-d[1])*(d[0]-d[2])
    if b>c: assert g>0
    else: assert_equal(g,0.)

def subsets():
    tested=0
    for n in range(1,19):
        for i in range(1,n+1):
            for j in range(1,i+1):
                for k in range(1,j+1):
                    if i+j+k<2*n: continue
                    d=(n,i,j,k)
                    got=[0]*4
                    for pos in range(4):
                        S=[t for t in range(4) if pos==0 or t!=pos]
                        weight=(sum(d)-3*n if pos==0 else n-d[pos])
                        assert weight>=0
                        assert sum(d[t] for t in S)>=2*n
                        for t in S: got[t]+=weight
                    assert tuple(got)==d
                    tested+=1
    return tested

def example():
    a,b=Rat(4,15),Rat(1,15)
    r=b/a
    assert a+b==Rat(1,3)<3*a/2==Rat(2,5)<(3*a+b*b/a)/2==Rat(49,120)
    total=Rat(0)
    for A in [(1-r,1-r,1-r,0),(r,r,r,1)]:
        T=[Rat(0)]*4
        for i,j in combinations(range(4),2):
            if j==3 and A[3]==0: continue
            if j==3: iB,jB=r/3,Rat(1,3)
            else: iB=jB=Rat(1,2)-A[3]*r/6
            T[i]+=iB
            T[j]+=jB
            assert A[i]*jB==A[j]*iB
            total+=(a if j<3 else b)*A[i]*jB
        assert T==[1,1,1,A[3]]
    assert total==Rat(49,120)
    return total

if __name__=="__main__":
    for _ in range(200):
        planes()
    check_barrier()
    ncases=0
    for i in range(1,31):
        for j in range(1,i+1):
            for k in range(1,j+1):
                triples(i,j,k)
                ncases+=1
    print(f"OK | coherent=200 | convexity=1536 | qutrit={ncases} | covers={subsets()} | p={example()}")
