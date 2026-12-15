"""Small direct tests for the identities in key.tex. NumPy only."""
import numpy as np
from itertools import product
from functools import reduce
from numpy.linalg import norm
rng=np.random.default_rng(313)
def kron(*args):return reduce(np.kron,args,np.array([1.]))
def check(x,y,tol=2e-11):
    if norm(np.asarray(x)-np.asarray(y))>tol: raise ValueError((x,y))
P=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
def nent(x):
    ee=np.linalg.eigvalsh(x)
    ee=ee[ee>1e-13]
    return ee@np.log(ee)
def unpack(x,m,S):
    T=[i for i in range(m) if i not in S]
    return x.reshape([2]*m).transpose(T+S).reshape(2**len(T),2**len(S))
def gram(x):
    return x@x.conj().T
def mat(x,m,S):
    return np.vstack([unpack(r,m,S).T for r in x])/np.sqrt(2)
def twirl(x):
    a,b=np.split(x,2)
    return kron(np.eye(2)/2,np.hsplit(a,2)[0]+np.hsplit(b,2)[1])
def cmig(x,y):
    a,b=twirl(x),twirl(y)
    return nent(x)+nent(y)-nent(x+y)-nent(a)-nent(b)+nent(a+b)
sing=np.array([[0,1],[-1,0]])/np.sqrt(2)
basis=np.array([sing,np.array([[0,1],[1,0]])/np.sqrt(2),np.diag([1,0]),np.diag([0,1])])
def trial(m):
    d=2**m
    def iso():
        return np.linalg.qr(rng.normal(size=(d,2))+1j*rng.normal(size=(d,2)))[0].T
    v,w=iso(),iso()
    inv=0
    for choices in product(range(2),repeat=m):
        S=[i for i in range(m) if choices[i]]
        f=len(S)
        V,W=unpack(v[0],m,S),unpack(w[0],m,S)
        a=kron(*([sing]*f)).reshape(2**f,2**f)
        X=W@a.T
        Q=V@X.T
        Y=V.conj().T@Q@V.conj()
        check(np.vdot(Q.T,Q),np.vdot(X,Q@V.conj()))
        check(norm(Q@V.conj())**2,np.vdot(X.T@V.conj(),Y))
        inv+=2**f*np.vdot(Q.T,Q)
        D=norm(Y)**2
        err=0
        for bb in product(basis,repeat=f):
            beta=kron(*bb).reshape(2**f,2**f)
            err+=abs(np.sum(beta*Y))**2
        check(D,err)
        A=gram(mat(v,m,S));B=gram(mat(w,m,S))
        BT=twirl(B)
        Delta=A-twirl(A)
        q=np.trace(BT@Delta@Delta).real
        r0=np.hsplit(np.vsplit(twirl(A),2)[0],2)[0]*2
        ss=0
        for i,k,j in product(range(2),repeat=3):
            src=np.outer(v[k],w[j]).reshape([2]*(2*m))
            perm=list(range(2*m))
            for t in S:perm[t],perm[t+m]=perm[t+m],perm[t]
            out=v[i].conj()@src.transpose(perm).reshape(d,d)
            O=unpack(v[k],m,S).T@unpack(v[i],m,S).conj()
            check(unpack(out,m,S),unpack(w[j],m,S)@O.T)
            ss+=norm(unpack(w[j],m,S)@(O-(i==k)*r0).T)**2
        check(q,ss/16)
        cj=cmig(A,BT)
        avg=np.mean([cmig(A,gram(kron(p,np.eye(2**f))@mat(w,m,S))) for p in P])
        if cj+1e-11<q**2/192 or cj>avg+1e-11:raise ValueError((q,cj,avg))
    check(inv,1)
for m in range(1,6):
    for _ in range(3):trial(m)
    print('m',m,'verified')
