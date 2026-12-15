"""Tests of the Gram-matrix martingale step, including complex matrices."""
import numpy as np
rng=np.random.default_rng(121515)
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def rnd():
    a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    return 2*a/np.linalg.norm(a)
def close(a,b):
    if np.max(abs(a-b))>1.e-8*max(1,np.max(abs(a)),np.max(abs(b))):
        raise ValueError((a,b))
def norm(a):return np.vdot(a,a).real
def matprod(a,b):return np.einsum('...ab,...cd->...abcd',a,b)/2
def check(x):
    w=x[1][:,:2]
    D,U=np.linalg.eigh(w.conj().T@w)
    S=((U*np.sqrt(D))@U.conj().T).T
    h=[b[:,:2] for b in x]
    g=[b[:,2:] for b in x]
    H=h[0]@S
    J=w@np.linalg.inv(S).T
    close(J.conj().T@J,np.eye(2))
    e=H@J.T
    f=h[2]@h[3].T
    m=matprod(e,f).ravel()
    t=matprod(g[0]@g[3].T,g[2]@g[1].T).transpose(0,3,2,1).ravel()
    p=norm(m)
    V=matprod(H@P@J.T,f).reshape(3,-1).T
    F=matprod(e,h[2]@P@h[3].T).reshape(3,-1).T
    Ws=[Y.conj().T@Y/p for Y in (V,F)]
    rs=[Y.conj().T@m/p for Y in (V,F)]
    zs=[Y.conj().T@t/p for Y in (V,F)]
    us=[np.linalg.solve(W,r-z) for W,r,z in zip(Ws,rs,zs)]
    costs=[np.vdot(r-z,u).real for r,z,u in zip(rs,zs,us)]
    close(rs[0].imag,0)
    a=rs[0].real
    close(Ws[0],np.eye(3)+1j*np.cross(a,np.eye(3)).T)
    return p,Ws,a,zs,us,costs
for i in range(1500):
    X=[rnd() for _ in range(4)]
    Y=[rnd()]+X[1:]
    w=rng.uniform()
    root=[np.vstack([np.sqrt(w)*X[0],np.sqrt(1-w)*Y[0]])]+X[1:]
    p,W,x,z,u,U=check(root)
    avg=0
    for weight,node in [(w,X),(1-w,Y)]:
        l,L,y,Z,v,T=check(node)
        dx=y-x
        de,df=np.array(Z)-np.array(z)
        close(de@de,df@df)
        A=dx-1j*np.cross(dx,u[0])-de
        B=-df
        J=np.vdot(A,np.linalg.solve(L[0],A)).real+np.vdot(B,np.linalg.solve(L[1],B)).real
        close(A,L[0]@(v[0]-u[0]))
        close(B,L[1]@(v[1]-u[1]))
        avg+=weight*l*(sum(T)-J)
    close(p*sum(U),avg)
print('1500 random complex Gram splits passed')
