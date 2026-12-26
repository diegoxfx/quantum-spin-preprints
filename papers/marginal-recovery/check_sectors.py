"""Check the completion exactly and principal tensors numerically."""
from math import comb, sqrt
from fractions import Fraction as Q
from itertools import combinations
import numpy as np
if not __debug__:
    raise RuntimeError('Use Python with assertions enabled.')

def completion(n,k,L):
    h=n-k
    g=Q(k+1,n)
    r=comb(n,h)-comb(n-L,h)
    t=g*sum(Q(comb(L,j)*comb(n-L,h-j),j*r) for j in range(1,min(h,L)+1))
    u=((L+1)*t-g)/L
    x=(1-t)/L
    y=g-u
    z=1-t-x-y
    assert min(x,y,z)>=0
    assert (t+x+y+z,u+y,t+L*x,g)==(1,g,1,g)
    assert L>1 or not y+z
    assert h>1 or x+y+z==0
    assert Q(r,comb(n,h))==1-Q(comb(k,L),comb(n,L))
    return float(t),float(u),float(g),r

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1.e-11,atol=1.e-11)

def particle(n,k,L):
    h=n-k
    t,u,g,r=completion(n,k,L)
    ins=list(combinations(range(n),k))
    outs=list(combinations(range(n),k+1))
    m=len(outs)
    V=np.zeros((n,m,len(ins)))
    for i,K in enumerate(ins):
        for j in set(range(n))-set(K):
            row=outs.index(tuple(sorted(K+(j,))))
            V[j,row,i]=(-1)**sum(x<j for x in K)/sqrt(h)
    close(sum(v.T@v for v in V),np.eye(len(ins)))
    T=V[:L].reshape(L*m,-1)/L
    B=np.zeros((L*m,L*m))
    hit=[]
    for j,K in enumerate(ins):
        count=len(set(range(L))-set(K))
        hit.append(float(count>0))
        if count:
            v=T[:,j]*L*sqrt(h/count)
            close(v@v,1.)
            B+=g/(r*count)*np.outer(v,v)
    close(T.T@B@T,g*np.diag(hit)/(r*h*L**2))
    occ=h*sum(v@v.T for v in V[:L])/L
    close(np.trace(B),t)
    close(np.trace(B@np.kron(np.eye(L),occ)),u)
    close(h*L**2*np.trace(T.T@B@T),g)

def first():
    H=2*(3+2*sqrt(2))/(6+2*sqrt(2))
    low=3-2*H
    Ns=[]
    Krows=[]
    def cross(a):
        return np.cross(a,np.eye(3)).T
    for pos in range(3):
        diag=np.full(3,H)
        diag[pos]=low
        N=np.kron(np.eye(2),np.diag(diag))
        Ns.append(N/3)
        frame=[]
        for i in range(3):
            for j in range(3):
                if (i==pos)==(j==pos):continue
                for s in (1,-1):
                    v=np.eye(3)[i]/(2 if pos==i else sqrt(2))
                    w=np.eye(3)[j]*s/(2 if pos==j else sqrt(2))
                    frame.append(np.r_[v,w])
                    T=np.vstack([cross(v),cross(w)])/2
                    K=T.T@N@T/3
                    close(np.diag(np.diag(K)),K)
                    Krows.append(np.sqrt(np.diag(K)))
        close(np.array(frame).T@np.array(frame),np.eye(6))
    close(sum(Ns),np.eye(6))
    B=np.array(Krows)
    close((B*B).sum(axis=0),np.ones(3))
    f=(6+2*sqrt(2))/9
    close(sum(B.sum(axis=1)**2)/9,f)
    close(B.mean(axis=0)*sqrt(len(B)),sqrt(f)*np.ones(3))
    assert (3+2*sqrt(2))/6<f<1-(3-2*sqrt(2))/78<1

if __name__=='__main__':
    count=0
    for n in range(2,42):
        for k in range(1,n):
            for L in range(1,n+1):
                completion(n,k,L)
                count+=1
                if n<=6: particle(n,k,L)
    print('Complete rational budgets:',count,'and matrix checks through six modes.')
    first()
    print('Receiver effects, frames, polar corrections and scores passed.')
