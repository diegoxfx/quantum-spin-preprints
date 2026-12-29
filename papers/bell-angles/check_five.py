"""Cross-check of the five-stage proof. Python 3 with NumPy."""
from fractions import Fraction as F
import numpy as np
from numpy.linalg import qr,norm,eigh,det
if not __debug__:raise RuntimeError("Assertions required")
rng=np.random.default_rng(292605)
def adj(A):return A.conj().T
def vec(k):return rng.normal(size=k)
def unit(k):
    x=vec(k);return x/norm(x)
def orth(k):return qr(vec((k,k)))[0]
I=np.eye(2);E=np.eye(4)
basis=np.array([I,1j*np.array([[0,1],[1,0]]),
                [[0,1],[-1,0]],1j*np.diag([1,-1])],complex)
def op(A,B):
    return np.array([[np.vdot(z,A@w@B)/2 for w in basis] for z in basis])
def rot():
    return np.einsum('i,ijk->jk',unit(4),basis)
def pos():
    u=rot();return u@np.diag(np.exp(rng.uniform(-1.7,1.7,2)))@adj(u)
def root(H):
    D,V=eigh(H);return (V*np.sqrt(D))@adj(V)
def impulse(D,V):
    # Scale the Gram and put v first by a real orthogonal change.
    U=V
    d=adj(U)@D@U
    scale=det(d).real**.25;d/=scale
    assert norm(d@d.conj()-E)<1e-7
    T=root(d)
    z=T[0]
    c=norm(z.real);s=norm(z.imag)
    assert abs(c*c-s*s-1)<1e-9
    A=z.real/c
    if s<1e-9:raise ValueError("Use nonscalar random inputs")
    B=z.imag/s
    Q=qr(np.stack([A,B],axis=1),mode="complete")[0]
    Q[:,0]=A;Q[:,1]=B
    assert norm(Q.T@Q-E)<1e-9
    C=E.astype(complex)
    C[:2,:2]=[[c,1j*s],[-1j*s,c]]
    T0=T@Q@C.conj()
    assert norm(T0[0]-E[0])<1e-9
    S=root(T0@adj(T0))
    R=np.linalg.solve(S,T0)
    assert norm(R.imag)<1e-8 and norm(R.real.T@R.real-E)<1e-8
    w=R.real[:,1];v=E[:,0]
    l=c*c+s*s;k=2*c*s
    N=np.linalg.solve(S,E-1j*k/l*np.outer(v,w))@np.diag([1]+[np.sqrt(l)]*3)
    assert norm(N@v-v)<1e-8
    assert norm(adj(N)@d@N-l*E-(1-l)*np.outer(w,w))<1e-6
    return U@N@U.T
def check():
    A=pos();B=pos();D=op(A,B)
    V=orth(4);v=V[:,0]
    h=rng.uniform(0,.5);a=2*h/(1+h*h)
    g=np.sqrt(1+h*h)/(1-h*h)
    R=rot();J=R@np.diag([1,-1])@adj(R)
    for side in (0,1):
        J0=op(J,I) if side else op(I,J)
        assert norm(J0.real)<1e-12
        T=g*(E-h*J0)
        P=I+a*J
        X=pos()
        D0=op(P,X) if side else op(X,P)
        assert abs(np.vdot(T@v,D0@T@v)-np.trace(X)/2)<1e-10
        N=impulse(T@D@T,V)
        M=T@N
        assert norm(M@v-T@v)<1e-7
        assert eigh(adj(M)@D@M)[0][-1]<=np.vdot(T@v,D@T@v).real+1.e-6
        for u in [unit(4),v,V[:,1],unit(4)]:
            z=N@u;d=z.real-u;e=z.imag
            delta=u@d
            assert delta>=-1e-8 and e@e<=d@d+4*delta+1e-7
            w=u+M@u
            assert norm(w)**2>=4+g*g*h*h/16-1e-7
def scalar():
    n=F(5,3)
    for j in range(1001):
        x=F(j,4000);C=1+x;f=1-3*x/2
        assert C<n and 2*C-n-4*x/n>=0
        assert f+3*C-2*n-2*x*(f+2)/n>=0
        assert 7-12*x/C-F(3,5)*(3-x)**2>=F(1,16)
        assert C+2*f-3*(1-x)**2/C-x*(3-x)**2/n>=x/16
if __name__=='__main__':
    scalar()
    for _ in range(1000):check()
    print("OK: 1001 rational points, 2000 products, 8000 unitary inputs")
