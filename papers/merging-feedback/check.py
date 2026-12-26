"""Finite checks for One bit of feedback in one-shot quantum state merging.

Run with Python 3.10+ and NumPy. These tests illustrate and cross-check
identities. They do not replace the dimension-independent proofs.
"""
from itertools import product, combinations_with_replacement
from math import sqrt
from fractions import Fraction as Q
import numpy as np

rng = np.random.default_rng(470127)
adj = lambda m: m.conj().T
def check(x, y):
    np.testing.assert_allclose(x, y, rtol=2e-12, atol=2e-12)

def complex_array(shape):
    return rng.standard_normal(shape)+1j*rng.standard_normal(shape)

def construct(d, compact):
    # V[a] is the conditional map on sender input a.
    D0 = d+1 if compact else d*(d-1)+1
    V = np.zeros((d,D0+d,d), dtype=complex)
    for a in range(d):
        for k in range(d):
            j = (k+1 if compact else 1+a*(d-1)+k-int(k>a)) if k!=a else 0
            V[a,j,k] = 1/sqrt(d+1)
        V[a,D0+a,a] = 1/sqrt(d+1)
    return V,D0

def families():
    for d in range(2,13):
        I = np.eye(d)
        z = np.exp(-2j*np.pi*np.outer(np.arange(d),np.arange(d))/d)/sqrt(d)
        for compact in (True,False):
            V,D0 = construct(d,compact)
            check(sum(adj(v)@v for v in V),I)
            for v in V:
                check(adj(v[:D0])@v[:D0], I/(d+1))
            for v in np.einsum('ab,bij->aij',z,V[:,D0:,:]):
                check(adj(v)@v,I/(d*(d+1)))
            P = np.array([adj(a)@b for a,b in product(V,repeat=2)])
            assert np.linalg.matrix_rank(P.reshape(d*d,-1),tol=1e-9)==d*d
            if not compact:
                B=complex_array((d,d))
                check(np.einsum('a,aij->ij',B.flatten(),P),(np.trace(B)*I+B)/(d+1))
                for L in range(1,d+1):
                    F=d/(d+1)*(1-L/d+L/d*sqrt(1+1/L))**2
                    B=I[:L].T@I[:L]*d/L
                    X=np.einsum('a,aij->ij',B.flatten(),P)
                    check(np.sqrt(np.linalg.eigvalsh(X)).mean()**2,F)
                    if L<d: assert F<1
        # Auxiliary two-flag variants and the explicit odd-prime block.
        if d>=3:
            for h in range(1,d):
                pi=list(range(d))
                if 2*h==d: pi[h:]=pi[h+1:]+[h]
                assert sorted(pi)==list(range(d))
                assert all(pi[(a-h)%d]!=(pi[a]+h)%d for a in range(d))
            if all(d%h for h in range(2,d)):
                pairs={( (b-a)%d, (b*b-a*a)%d) for a,b in product(range(d),repeat=2) if a!=b}
                assert len(pairs)==d*(d-1)
            ph=np.exp(2j*np.pi*rng.random((d,d)))
            U=np.array([np.roll(I,a,axis=0)*ph[a] for a in range(d)])
            cross=np.array([(adj(U[a])@U[b]).flatten() for a in range(d)
                            for b in range(d) if a!=b])
            assert np.linalg.matrix_rank(cross,tol=1e-9)==d*(d-1)
    print("Two flags, compression and polar curve checked through d=12.")
    print("d=2 and L=1:",(3+2*sqrt(2))/6)

def compact_minimal():
    for d in range(2,13):
        I=np.eye(d)
        X=np.roll(I,1,axis=0)
        Z=np.diag(np.exp(2j*np.pi*np.arange(d)/d))
        if d==2:
            Y=1j*X@Z
            mats=[X,Y,Z]
            weights=np.array([[3/4,1/4,1/2],[1/4,3/4,1/2]])/3
            bases=[X,Y]
        else:
            bases=[Z,X@Z]
            mats=[np.linalg.matrix_power(X,r) for r in range(1,d)]+bases
            weights=np.ones((2,d+1))/(2*d)
            weights[0,-1]=weights[1,-2]=0
        for b in range(2):
            vectors=np.linalg.eig(bases[b])[1]
            check(adj(vectors)@vectors,I)
            for v in vectors.T:
                row=np.array([sqrt(p)*v.conj()@M for p,M in zip(weights[b],mats)])
                check(adj(row)@row,I/(2*d))
        def compression(B):
            return sum(p*adj(M)@B@M for p,M in zip(weights.sum(axis=0),mats))
        check(compression(I),I)
        basis=np.eye(d*d).reshape(-1,d,d)
        T=np.array([compression(E).ravel() for E in basis])
        assert np.linalg.matrix_rank(T,tol=1.e-9)==d*d
        if d==2:
            for M in mats: check(compression(M),-M/3)
    lo=Q(1414213562373095,10**15);hi=lo+Q(1,10**15)
    assert lo*lo<2<hi*hi
    assert ((3+2*hi)/6)**104<Q(1,20)
    assert Q(4999,5000)*((3+2*lo)/6)**103>Q(1,20)
    print("Minimal laboratories and the 104-trial threshold checked.")

def third_moments():
    for p in (5,7,11,17):
        for r in range(1,4):
            seen=set()
            for indices in combinations_with_replacement(range(p),r):
                v=tuple(sum(pow(a,j,p) for a in indices)%p for j in (1,2,3))
                assert v not in seen
                seen.add(v)
    for m in range(2,7):
        phase=(1j)**np.array(list(product(range(4),repeat=m)))
        for L in (2,3):
            B=complex_array((m,L))
            B=B@adj(B)
            B/=np.trace(B)
            C=B-np.diag(np.diag(B))
            U=np.einsum("ki,ij,kj->k",phase.conj(),C,phase).real
            for j in range(1,m+1):
                M=C[:j,:j]
                T=np.einsum("ki,ij,kj->k",phase[:,:j].conj(),M,phase[:,:j]).real
                check((T*T).mean(),np.trace(M@M))
                check((T*U).mean(),np.trace(M@M))
                check((T*T*U).mean(),2*np.trace(M@M@M))
    print("Multisets and mixed third moments checked.")

def coefficients():
    # Coefficientwise polynomial identities over rational numbers.
    x=np.polynomial.Polynomial([Q(0),Q(1)])
    u=x*(1+2*x)
    b=u*Q(1,8)+u*u+u**3*Q(530,16)
    loss=1-(1-b)**2
    assert list(loss.coef[:3])==[0,Q(1,4),Q(159,64)]
    def exact(r):
        return sum(c*r**j for j,c in enumerate(loss.coef))
    assert 1-exact(Q(1,10))==Q(8342264896,10**10)
    for k in (10,20,50,100,1000,10000):
        print("L/K = %d, guaranteed relative fidelity %.12f"%(k,1-exact(Q(1,k))))
    # Check the squaring step in the finite lower examples.
    for L in (9,10,25,100,1000):
        assert (1-Q(1,8*L)+Q(25,32*L*L))**2<=1-Q(1,4*L)+Q(2,L*L)

if __name__=='__main__':
    families()
    compact_minimal()
    third_moments()
    coefficients()
