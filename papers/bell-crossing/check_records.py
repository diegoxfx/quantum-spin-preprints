"""Exact leaf counts and numerical tests of the phase projection in Sections 13-14."""
from fractions import Fraction as F
from itertools import product
from functools import reduce
import numpy as np

I=np.eye(2,dtype=np.int64)
J=np.array([[0,1],[-1,0]],dtype=np.int64)
X=np.array([[0,1],[1,0]],dtype=np.int64)
Z=np.diag([1,-1])
pauli=(I,J,X,Z)
def tensor(*xs):
    return reduce(np.kron,xs)

def vec(fn):
    return np.array([fn(*s) for s in product(range(2),repeat=4)],dtype=np.int64)

def counts():
    a0=vec(lambda a,b,c,d: a==b and c==d)
    a1=vec(lambda a,b,c,d: a==d and b==c)
    target=vec(lambda a,b,c,d: a==c and b==d)
    label=np.array([tensor(p,q,I,I)@target for p,q in product(pauli,repeat=2)])
    rotations=np.array([tensor(*p) for p in product(pauli,repeat=4)])
    dist=np.zeros(16,dtype=np.int64)
    flag_leaves=[]
    for h in product((-1,1),repeat=4):
        op=tensor(h[0]*J,h[1]*J,h[2]*I,h[3]*I)
        b=op@a1
        c=F(int(a0@b),64)
        p=F(int((a0+b)@(a0+b)),128)
        assert abs(c)==F(1,32) and p==F(1,16)+c
        if c>0:
            assert p==F(3,32)
            flag_leaves.append((False,1,p))
            continue
        assert p==F(1,32) and np.array_equal(a0+b,target)
        hits=np.abs((rotations@(a0+b))@label.T)
        assert np.isin(hits,[0,4]).all() and (np.sum(hits==4,axis=1)==1).all()
        dist+=np.sum(hits==4,axis=0)
        flag_leaves.append((True,len(hits),p))
    n=sum(h for h,_,_ in flag_leaves)
    k=sum(l for h,l,_ in flag_leaves if h)
    assert (len(flag_leaves),n,k)==(16,8,2048)
    assert np.all(dist==128)
    assert sum(p for h,_,p in flag_leaves if h)==F(1,4)
    assert sum(p for _,_,p in flag_leaves)==1
    assert sum(l*2**(-12 if h else -4) for h,l,_ in flag_leaves)==1
    assert (2**11 < k+8 == 2056 <= 2**12) and (2**3 < n+8 == 16 <= 2**4)
    assert F(1,4)*8192==k and F(1,4)*32==n
    for z in (F(1,100),F(1,3),F(2,3),F(1)):
        q=(2-z)/4
        assert sum(F(1,16)+z*(p-F(1,16)) for h,_,p in flag_leaves if h)==q
        for extra,N in [(0,n),(8,k)]:
            assert F(N,2**(4+extra))+F(8,16)==1
            assert sum((4+extra*h)*(F(1,16)+z*(p-F(1,16)))
                       for h,_,p in flag_leaves)==(8-2*z if extra else 4)
            assert 1-2*q>=0

def mean_depth():
    # For d >= 4 check the vertices where max(c,3c-1/32) changes
    # slope on 0 <= c <= 1/32. Negative c makes both bounds immediate.
    for d in range(1,9):
        if d<4:
            vertices=[(F(0),F(0)),(F(0),F(1,4))]
        else:
            vertices=[(c,max(c,3*c-F(1,32))) for c in [F(0),F(1,64),F(1,32)]]
        for c,p in vertices:
            assert (d-2)*(p+c)+F(1,2**d)>=8*c
            assert (d-3)*p+F(1,2**d)>=4*c
            if (d-2)*(p+c)+F(1,2**d)==8*c:
                assert d in (4,5) and p<=2*c
                if p==2*c: assert d==4 and c==F(1,32)
    # The left sides for positive c increase for d >= 7
    # if one drops the nonnegative prefix term.
    for D in [4,12]:
        for d in range(1,D+4):
            for h in [F(0),F(1,2**(D+1))]:
                gap=(d-D-2)*h+F(1,2**d)
                assert gap>=0
                assert (gap==0)==(d in (D,D+1) and h!=0)
                assert (d-D-1)*2*h+F(1,2**d)>=0
        for z in [F(1,1000),F(1,2),F(1)]:
            assert z*(1+F(D+8,4))+(1-z)*(2+F(D,2))==4+(D-4)*(2-z)/4

def projection():
    rng=np.random.default_rng(20261215)
    def unit():
        u,_,v=np.linalg.svd(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))
        return u@v
    def pos():
        s=unit()@np.diag(np.exp(rng.uniform(-1,1,2)))
        return s@s.conj().T
    def reg():
        return unit()@pos()
    def mag(A):return abs(np.linalg.det(A))
    for _ in range(1500):
        P,T,M,L=reg(),reg(),reg(),reg()
        X=P.conj().T@T
        phase=np.linalg.det(X)/mag(X)
        def proj(x,l):
            return (x+l*(np.trace(x)*I-x).conj().T)/2
        U,s,V=np.linalg.svd(X)
        w=sum(s)/2
        W=proj(X,phase)/w
        np.testing.assert_allclose(W,U@V,atol=2.e-10)
        t=rng.uniform(.1,.9)
        X2=-t/(1-t)*X
        np.testing.assert_allclose(np.linalg.det(X2)/mag(X2),phase,atol=2.e-10)
        np.testing.assert_allclose(t*proj(X,phase)+(1-t)*proj(X2,phase),np.zeros((2,2)),atol=2.e-10)
        guess=np.exp(1j*rng.uniform(-np.pi,np.pi))
        assert np.linalg.norm(proj(X,phase)-proj(X,guess),2)<=w*abs(phase-guess)+1.e-10
        R=-M@np.linalg.solve(P,T)@L
        u=np.exp(rng.uniform(-1,1))
        z=w*np.linalg.norm(u*M@W@L-R/u)**2
        assert z+1.e-9>=8*mag(M)*mag(T@L)

if __name__=='__main__':
    counts()
    mean_depth()
    projection()
    print("16 and 2056 records checked exactly. 1500 numerical projection checks passed.")
