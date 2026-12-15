"""Algebra checks for large.tex and boundary.tex. No optimization or numerical certificate."""
import numpy as np
from itertools import permutations
rng=np.random.default_rng(421)
K=np.kron
def matrix(n):
    return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
def adj(x):
    return x.conj().T
def herm(n):
    x=matrix(n)
    return (x+adj(x))/2
def check(x,y):
    np.testing.assert_allclose(x,y,rtol=1e-10,atol=1e-10)
def sq(x):
    return np.vdot(x,x).real
sig=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
s0=np.array([0,1,-1,0])/np.sqrt(2)
basis=np.stack([K(x,np.eye(2))@s0 for x in sig],axis=-1)
for d in [3,4,5,8]:
    m=d*(d-1)//2
    n=d*(d+1)//2
    k=m/n
    N=d*d
    F=np.eye(N).reshape(d,d,N).transpose(1,0,2).reshape(N,N)
    P=(np.eye(N)-F)/2
    Q=np.eye(N)-P
    v=np.eye(d).reshape(-1)
    phi=np.outer(v,v)/d
    def pt(X):
        return X.reshape(d,d,d,d).transpose(0,3,2,1).reshape(N,N)
    for _ in range(4):
        X=herm(4*N)
        y=X.reshape(N,4,N,4)
        Y=np.einsum('ax,iajb,by->xyij',basis.conj(),y,basis)
        # Direct spin-flip on Bob's qubit and partial transpose on Bob's reference.
        t=X.reshape(d,d,2,2,d,d,2,2).transpose(0,5,2,7,4,1,6,3).reshape(N,4,N,4)
        B=K(np.eye(2),sig[2])@basis
        G=np.einsum('ax,iajb,by->xyij',B.conj(),t,B)
        H=sum(Y[j,j] for j in [1,2,3])
        check(2*pt(G[0,0]),H-Y[0,0])
        U=np.trace(Q@(H-Y[0,0]))/n
        V=np.trace(P@(Y[0,0]-H))/m
        check(np.trace((np.eye(N)-phi)@G[0,0]),(N-1)*(U-V)/4)
        for i,j,k0 in [(1,2,3),(2,3,1),(3,1,2)]:
            check(2*pt(G[0,i]),Y[i,0]-Y[0,i]+1j*(Y[j,k0]-Y[k0,j]))
            W=2*pt(phi@G[0,i])
            M=(W@F)[:d,:d]
            check(W,K(np.eye(d),M)@F)
            check(4*sq(P@W@P),(d-2)*sq(M)+abs(np.trace(M))**2)
            check(4*sq(Q@W@P),d*sq(M)-abs(np.trace(M))**2)
        A,B=herm(2*d),herm(2*d)
        for R in [A,B]:
            R-=np.trace(R)/(2*d)*np.eye(2*d)
        L=K(A,B).reshape(d,2,d,2,d,2,d,2).transpose(0,2,1,3,4,6,5,7).reshape(4*N,4*N)
        ar,br=[np.trace(r.reshape(d,2,d,2),axis1=1,axis2=3) for r in [A,B]]
        check(np.trace(K(P,np.eye(4))@L)/(4*m),-np.trace(ar@br)/(8*m))
        p=rng.random()
        s,v=(1-p)/2,(1+p)/2
        D0=v+s*(3*k+1)/2
        b0=3*v+3*s*(k-1)/2
        c,u,w=rng.random(3)
        a=(k*(c+1)+w+1-3*c+u)/4
        b=k*(c+1)+w-a
        check(s*(3*a+b)+v*(1+3*c),D0+b0*c+s*(u+3*w)/2)
        check(3*D0+b0,6*(v+s*k))
print("Checked qubit and reference blocks, projection identities, covariance and fidelity denominators.")
for d in [3,4,5]:
    n=d*(d+1)//2
    m=d*(d-1)//2
    N=d*d
    F=np.eye(N).reshape(d,d,N).transpose(1,0,2).reshape(N,N)
    P=(np.eye(N)-F)/2
    Q=np.eye(N)-P
    v=np.eye(d).reshape(-1)
    phi=np.outer(v,v)/d
    C=K(P,np.eye(4)-np.outer(s0,s0))
    E=K(P,np.outer(s0,s0))
    I=np.eye(4*N)
    X=(I-C)@herm(4*N)@(I-C)
    Y=np.einsum('ax,iajb,by->xyij',basis.conj(),X.reshape(N,4,N,4),basis)
    t=X.reshape(d,d,2,2,d,d,2,2).transpose(0,5,2,7,4,1,6,3).reshape(N,4,N,4)
    B=K(np.eye(2),sig[2])@basis
    G=np.einsum('ax,iajb,by->xyij',B.conj(),t,B)
    H=sum(Y[j,j] for j in [1,2,3])
    w=np.trace(Q@(H/3+Y[0,0]))/n-np.trace(P@(H/3+Y[0,0]))/n
    check(sum(np.trace(phi@G[i,i]) for i in [1,2,3]),3*(d+1)*w/4)
    L=[herm(d) for _ in range(3)]
    M=[herm(d) for _ in range(3)]
    def group(Z):
        return Z.reshape(d,2,d,2,d,2,d,2).transpose(0,2,1,3,4,6,5,7).reshape(4*N,4*N)
    LA=sum(K(l,sig[i+1]) for i,l in enumerate(L))
    MB=sum(K(l,sig[i+1]) for i,l in enumerate(M))
    R=group(K(np.eye(2*d),MB))
    check(np.trace(E@R@X).real,sum(np.trace(K(l,np.eye(d))@Q@Y[i+1,0]@P).real for i,l in enumerate(M)))
    for i,l in enumerate(M):
        h=l-np.trace(l)*np.eye(d)/d
        j=1+(i+1)%3
        k=1+(i+2)%3
        D=Y[i+1,0]-Y[0,i+1]+1j*(Y[j,k]-Y[k,j])
        check(np.trace(K(h,np.eye(d))@D@F),2*h.reshape(-1).conj()@G[0,i+1]@v)
        for a in [1,2,3]:
            for b in [1,2,3]:
                Z=(Y[0,0]+H)*(a==b)-Y[a,b]-Y[b,a]
                for l in [1,2,3]:
                    eps=int((a,l,b) in [(1,2,3),(2,3,1),(3,1,2)])-int((a,l,b) in [(2,1,3),(3,2,1),(1,3,2)])
                    Z+=1j*eps*(Y[0,l]+Y[l,0])
                check(np.trace(F@Z)/(2*d),np.trace(phi@G[a,b]))
    q=sum(np.trace(P@K(l,b))/m for l,b in zip(L,M))
    TT=group(K(LA+K(herm(d),np.eye(2)),MB+K(herm(d),np.eye(2))))
    check(np.trace((C/3-E)@TT)/m,4*q/3)
    D=sum(K((K(l,np.eye(d))-K(np.eye(d),b))@P,np.outer(basis[:,i+1],s0)) for i,(l,b) in enumerate(zip(L,M)))
    check(sq(D)/m,sum(sq(l) for l in L+M)/d-2*q)
print("Checked stability contractions including sign, traced PPT defect w and all quadratic terms.")

for d in [3,4,6]:
    N=d*d
    F=np.eye(N).reshape(d,d,N).transpose(1,0,2).reshape(N,N)
    P=(np.eye(N)-F)/2
    Q=np.eye(N)-P
    v=np.eye(d).reshape(-1)
    phi=np.outer(v,v)/d
    def pt(X):
        return X.reshape(d,d,d,d).transpose(0,3,2,1).reshape(N,N)
    H=[[None]*3 for _ in range(3)]
    def center(X):
        Y=Q@X@Q
        A=np.trace(Y.reshape(d,d,d,d),axis1=1,axis2=3)
        B=4*(A-np.trace(A)*np.eye(d)/(2*d+2))/(d+2)
        return Y-Q@K(B,np.eye(d))@Q
    for i in range(3):
        for j in range(i+1):
            H[i][j]=H[j][i]=center(herm(N))*.05+Q*(i==j)*d/(2*(d+1))
    Hsum=sum(H[i][i] for i in range(3))
    Z=[center(herm(N)) for _ in range(3)]
    G=[[pt((Hsum-F/2)*(i==j)-H[i][j]+1j*sum((int((i,k,j) in [(0,1,2),(1,2,0),(2,0,1)])-int((i,k,j) in [(0,2,1),(2,1,0),(1,0,2)]))*Z[k] for k in range(3))) for j in range(3)] for i in range(3)]
    L=[herm(d) for _ in range(3)]
    L=[l-np.trace(l)*np.eye(d)/d for l in L]
    q=sum(sq(l) for l in L)
    def V(s):
        return [K(l,np.eye(d))+s*K(np.eye(d),l.T) for l in L]
    def W(s):
        vs=V(s)
        return sum(np.trace(vs[i]@G[i][j]@vs[j]) for i in range(3) for j in range(3))
    check(W(1)+W(-1),2*(d-1)*q)
    M=[K(l,np.eye(d))-K(np.eye(d),l) for l in L]
    check(W(-1),sum(np.trace(M[i]@((i==j)*Hsum-H[j][i])@M[j]) for i in range(3) for j in range(3)))
    Rs=[(np.eye(N)-phi)@X@(np.eye(N)-phi) for X in V(1)]
    check(sum(np.trace(Rs[i]@G[i][j]@Rs[j]) for i in range(3) for j in range(3)),(1-2/d)*(2*d*q-W(-1)))
    for i,l in enumerate(L):
        Z=Q@matrix(N)@P
        B=Q@herm(N)@Q
        D=Z-Z.conj().T+B
        R=(np.eye(N)-phi)@V(1)[i]@(np.eye(N)-phi)
        U=np.trace(K(l,np.eye(d))@Z).real
        J=np.trace(K(l,np.eye(d))@D@F).real
        check(np.trace(R@pt(D)/2).real,(1-2/d)*(2*U+J))
print("Checked corrected stability contraction, triplet cost sum and complementary cost.")
