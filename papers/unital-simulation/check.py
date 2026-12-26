"""Channel witnesses. Run with Python 3.10+ and NumPy.

Checks finite-sector formulas, including explicit CP domination by a
twirled polar channel for n=3,5. The asymptotic proof is in the paper.
"""
from itertools import combinations, permutations
from fractions import Fraction as Q
from math import comb, sqrt, fsum, lgamma, exp
import numpy as np

def close(x,y):
    np.testing.assert_allclose(x,y,rtol=1e-10,atol=1e-11)

def lists(n):
    k=n//2
    rows=list(combinations(range(n),k+1))
    cols=list(combinations(range(n),k))
    d=len(cols)
    assert len(rows)==d
    V=np.zeros((n,d,d))
    for i in range(n):
        for a,S in enumerate(cols):
            if i in S: continue
            T=tuple(sorted((i,)+S))
            V[i,rows.index(T),a]=(-1)**sum(j<i for j in S)/sqrt(k+1)
    return rows,cols,V

def action(basis,perm):
    idx=[]; signs=[]
    for S in basis:
        u=[perm[i] for i in S]
        idx.append(basis.index(tuple(sorted(u))))
        signs.append((-1)**sum(i>j for i,j in combinations(u,2)))
    return np.array(idx),np.array(signs)

def twirl(U,n,rows,cols):
    d=len(cols)
    # Use output-first flattening for every Choi matrix here.
    chars=np.array([[int(i in T)-int(i in S) for i in range(n)]
                    for T in rows for S in cols])
    keep=np.all(chars[:,None,:]==chars[None,:,:],axis=-1)
    Z=np.zeros((d*d,d*d))
    count=0
    for p in permutations(range(n)):
        a,b=action(rows,p)
        c,e=action(cols,p)
        ix=(d*a[:,None]+c[None,:]).ravel()
        u=U.reshape(len(U),-1)*(b[:,None]*e[None,:]).ravel()
        Z[np.ix_(ix,ix)]+=u.T@u
        count+=1
    return Z*keep/count

def sector(n):
    rows,cols,V=lists(n)
    h=(n+1)//2
    d=len(rows)
    I=np.eye(d)
    close(sum(x.T@x for x in V),I)
    close(sum(x@x.T for x in V),I)
    v=V.reshape(n,-1)
    close(v@v.T,np.eye(n)*d/n)
    for L in range(1,n+1):
        stack=V[:L].reshape(L*d,d)/sqrt(L)
        q,s,r=np.linalg.svd(stack,full_matrices=False)
        U=(q@r).reshape(L,d,d)
        close(sum(u.T@u for u in U),I)
        pay=n*np.linalg.norm(U.reshape(L,-1)@v.T/d)**2
        close(pay,n*(s.sum()/d)**2)
        phi=fsum(comb(L,j)*comb(n-L,h-j)*sqrt(j/L)/d
                 for j in range(0,min(h,L)+1))
        close(pay,n/h*phi**2)
        if n<=5:
            J=twirl(U,n,rows,cols)
            diff=J-pay*(v.T@v)
            assert np.linalg.eigvalsh(diff)[0]>-1.e-10
            close(diff@v.T,0)
            close(np.trace(J),d)
        print("n=%d, d=%d, L=%d, finite optimal error %.12g"%(n,d,L,1-pay))

def limit(L):
    amp=fsum(comb(L,j)/2**L*sqrt(2*j/L) for j in range(L+1))
    g2=exp(2*(lgamma(L+0.5)-lgamma(L)))/L
    lower=1-amp**2
    upper=1/(L+1)
    assert 1-g2<=lower+1.e-10 and lower<=upper+1.e-10
    print("%4d   %.11f   %.11f   %.11f   %.8f"%(
        L,1-g2,lower,upper,(lower-1/(4*L))*L**2))

if __name__=="__main__":
    for n in (3,5,7):
        sector(n)
    assert 2*Q(15,128)-Q(1,8)**2==Q(7,32)
    assert 1-Q(1,2)-Q(1,8)-Q(1,16)-Q(5,128)-Q(7,256)==Q(63,256)
    print("   L   Schur error     lower bound     upper bound     scaled residual")
    for L in (1,2,3,4,8,16,32,64,128,256,512,1024):
        limit(L)
