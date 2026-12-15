"""Checks for robust.tex with generic and ill-conditioned matrix pairs."""
import numpy as np
from math import sqrt
rng=np.random.default_rng(11234)
def rnd():return rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
def norm(x): return np.linalg.norm(x)
def close(a,b,tol=1e-7):
    if np.max(abs(a-b))>tol*max(1,np.max(abs(a)),np.max(abs(b))):
        raise ValueError((a,b))
def outer(x,y):return np.einsum('ab,cd->abcd',x,y)
J=np.array([[0.,1.],[-1.,0.]])
I=np.eye(2)
H=outer(I,I).transpose(0,2,1,3)
Y=H/2
A=3
def unitary():return np.linalg.qr(rnd())[0]
def invflip(x):return J@x.conj()@J.T
def flip(v):return np.einsum('ia,jb,kc,ld,abcd->ijkl',J,J,J,J,v)
def swap(x):return x.transpose(0,3,2,1)
def matproj(x,y,z):
    k=np.einsum('abcd,cd->ab',z,y.conj())/norm(y)**2
    K=outer(k,y)
    orth=outer(invflip(x),y)
    orth=orth/norm(orth)
    rem=np.vdot(orth,z)*orth
    return K,K-rem
def process(M,N,L,S,lam):
    m=outer(M,N)
    n=swap(outer(L,S))
    V=m+n
    h=np.vdot(H,V)/4
    phase=np.exp(-1j*np.angle(h))
    M=phase*M
    L=phase*L
    m=m*phase
    n=n*phase
    V=phase*V
    tau=abs(h)
    D=V-tau*H
    e=norm(D)
    a=np.linalg.det(M)*np.linalg.det(N)
    b=np.linalg.det(L)*np.linalg.det(S)
    c=np.sum(flip(m)*n)
    s=np.sum(flip(V)*V)/2
    close(s,2*a+2*b+c,1e-5)
    close(np.linalg.det(V.reshape(4,4)),-b*(b+c),1e-5)
    close(np.linalg.det(swap(V).reshape(4,4)),-a*(a+c),1e-5)
    assert min(abs(a),abs(b))>=tau*(tau-e)-1.e-6
    assert abs(2*(a+b)-4*tau**2) <= e**2 + 1.e-6
    B=(1+lam)*(1+lam/2)
    T=0
    K=0
    Loss=0
    for X,Z,vec in ((M,N,V),(N,M,V.transpose(2,3,0,1)),(L,S,swap(V)),(S,L,swap(V).transpose(2,3,0,1))):
        f=outer(X,Z)
        g=(1+lam)*f-lam*vec
        v=matproj(X,Z,vec)[0]
        Pi=matproj(X,Z,g)[1]
        t=4*abs(np.linalg.det(X))**2*norm(Z)**2/norm(X)**2
        # Deduct the joint imaginary costs while retaining the real component.
        res=f-matproj(X,Z,f)[1]
        zr=np.vdot(res,vec).real/norm(res)
        l=norm(g-Pi)**2-lam**2*(norm(v)**2-zr**2)
        assert l>=B*t+lam**2*norm(V)**2-2*lam*(1+lam)*norm(v)**2-1.e-5
        T+=t/2
        K+=norm(v)**2
        Loss+=l/2
    assert T>=8*tau**2-2*e**2-1.e-6
    assert K<=4*tau**2+5*e**2+1.e-6
    coef=2*(B-1/A)+5*lam*(1+lam)-2*lam**2
    assert Loss-T/A>=8*(1+lam+lam*lam-1/A)*tau**2-coef*e**2-1.e-6
    return ((8*tau*tau-T)/e**2,(K-4*tau*tau)/e**2,(8*(1+lam+lam*lam-1/A)*tau**2-Loss+T/A)/e**2)
if __name__=='__main__':
    for cond in [None,1.,10.,100.,1000.]:
        result=[]
        for j in range(1500):
            if cond is None:
                args=[rnd() for i in range(4)]
            else:
                U,V=unitary(),unitary()
                M=U@np.diag([sqrt(cond),1/sqrt(cond)])@V
                N=np.linalg.inv(M).T
                amp=10**rng.uniform(-3,0)/sqrt(cond)
                args=[x+amp*rnd() for x in (M,N,M@J,N@J)]
            result.append(process(*args,rng.uniform()))
        print('condition',cond,'maxima',np.max(result,axis=0))
