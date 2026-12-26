"""Exact scalar checks and independent finite operator checks for the qubit helper."""
from math import sqrt, comb
from fractions import Fraction as Q
import numpy as np
import sympy as sp
from numpy.linalg import norm, eigvalsh
from numpy.polynomial.legendre import leggauss

if not __debug__:
    raise ValueError("Enable assertions.")

B, A, q, v, R, t, G, L = sp.symbols('B A q v R t G L', real=True)
u, D = 2*q-A, B-q**2+q*A
lhs = (D+u**2)*(L+q**2*G) + D**2*G + 2*D*u*q*G
rhs = (B+3*q**2-3*q*A+A**2)*L + ((B+q**2)**2+D*q**2)*G
assert sp.expand(lhs-rhs)==0
assert sp.expand(3*(2+2*v)+4*(1-v)*(sp.Rational(8,3)+2*v/9)
                 -sp.Rational(50,3)+34*v/9+8*v*v/9)==0
assert 12+(Q(9,2)+1+Q(9,4))*Q(26,9)<35
assert Q(50,3)+2==Q(56,3) and 35+18==53 and 53<56
assert sp.expand(R**2-(R+3*t)*(R-3*t))==9*t*t
assert sp.expand(sp.diff((R-q*q)**2/504,q,2)/2+(R-3*q*q)/252)==0
print('Exact scalar curvature checks passed')

def dicke(d):
    W=np.zeros((2**d,d+1))
    for i in range(2**d):
        j=i.bit_count()
        W[i,j]=1/sqrt(comb(d,j))
    return W

def adj(a):
    return a.conj().T

def proj(w):
    return np.outer(w,w.conj())

def score(X):
    return np.sqrt(eigvalsh(X).clip(0)).sum()**2/len(X)

def encoding(d):
    V=np.zeros((2,d+1,d))
    for k in range(d):
        V[0,k,k]=sqrt((d-k)/(d+1))
        V[1,k+1,k]=sqrt((k+1)/(d+1))
    return V

def distribution(d):
    js=np.arange(d+1)
    if d<=3:
        b=np.zeros(d+1)
        b[1:]=.5/js[1:]
        b[0]=1-b.sum()
        return b
    def weights(u):
        b=js/(1+u*js)**2
        return b/b.sum()
    l,h=0.,1.
    while weights(h)@js>d/2:
        h*=2
    for _ in range(85):
        u=(l+h)/2
        if weights(u)@js>d/2: l=u
        else: h=u
    return weights(h)

def numerical_twirl(d,b,V):
    # Conjugate the diagonal seed by real rotations, integrate over
    # cos(theta) and project onto equal magnetic weights for azimuths.
    W=dicke(d)
    inds=np.array([x-j for x in range(2) for j in range(d+1)])
    total=0.
    favg=0.
    for c,w in zip(*leggauss(d+2)):
        a,h=sqrt((1+c)/2),sqrt((1-c)/2)
        U=np.array([[a,-h],[h,a]])
        J=U
        for _ in range(d-1):
            J=np.kron(J,U)
        S=W.T@J@W
        Y=(S*b)@S.T
        total=total+(w/2)*np.kron(proj(U[:,1]),Y)
        T=np.einsum('a,aji->ji',U[:,1],V)
        favg+=w/2*score(T.T@Y@T)/d
    total=total*(inds[:,None]==inds[None,:])*2*(d+1)
    assert norm(total-np.eye(len(total)))<4e-13
    return favg*2*(d+1)

for d in range(2,51):
    js=np.arange(d+1)
    b=distribution(d)
    assert min(b)>=0 and abs(sum(b)-1)<4e-14 and abs(js@b-d/2)<2e-12
    sep=2*np.sqrt(js*b).sum()**2/d**2
    forward=2*np.sqrt(js).sum()**2/(d*d*(d+1))
    assert 0<forward<sep<=1+6e-15 and (sep>1-1e-12)==(d<=3)
    if d>8: continue
    V=encoding(d)
    flat=V.reshape(-1,d)
    assert norm(flat.T@flat-np.eye(d))<1e-14
    assert abs(numerical_twirl(d,b,V)-sep)<4e-13
    assert abs(2*score(V[1].T@V[1])/d-forward)<4e-14
    print('d',d,'forward',forward,'SEP',sep)

W=dicke(3)
J=dicke(2)
red=np.kron(J.T,np.eye(2))@W
a=1.5/(3+(1+sqrt(2))**2)
b=.5-a
beta=(red@np.diag([a,b,b,a])@red.T).reshape(3,2,3,2)
two=sum(score(beta[:,i,:,i]) for i in range(2))
assert abs(two-(6+2*sqrt(2))/9)<2e-15 and two<503/504
print('d=3 projective two-message, upper',two,503/504)

rng=np.random.default_rng(571325)
sig=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
eye=np.eye(2)
def spin(h): return np.einsum('a,aij->ij',h,sig)
def unit():
    v=rng.normal(size=3)
    return v/norm(v)
def tracepart(beta,P):
    return J.T@np.einsum('iajb,ba->ij',beta.reshape(4,2,4,2),P)@J
def vals(beta,x):
    M=tracepart(beta,eye+spin(x))
    p=np.trace(M).real
    s=x@x
    X=M-p*np.eye(3)/3
    return (2*norm(X)**2/(3*(1-s+p))+(1-s)**2/504,p-score(M),X)
def random_state():
    z=rng.normal(size=(4,int(rng.integers(1,5))))
    z=z+1j*rng.normal(size=z.shape)
    return W@z@adj(z)@W.T/norm(z)**2
def yg(X):
    T=J@X@J.T
    Y=np.array([np.trace(np.kron(s,eye)@T).real for s in sig])
    G=np.array([[np.trace(np.kron(s,t)@T).real for s in sig] for t in sig])
    assert abs(norm(X)**2-(Y@Y)/2-norm(G)**2/4)<1e-12
    return Y,G
for _ in range(400):
    beta,gamma=random_state(),random_state()
    x=unit()*rng.random()
    y=unit()*rng.random()
    h=unit()
    base=vals(beta,x)
    end=vals(beta,h)
    assert end[0]<=end[1]+2e-12
    assert vals(beta,(x+y)/2)[0]<=(base[0]+vals(beta,y)[0])/2+2e-12
    assert vals((beta+gamma)/2,x)[0]<=(base[0]+vals(gamma,x)[0])/2+2e-12
    q=h@x
    w=x-q*h
    Y,G=yg(base[2])
    U,H=yg(vals(beta,h)[2]-vals(beta,np.zeros(3))[2])
    a,T=yg(vals(beta,np.zeros(3))[2])
    T=T+np.eye(3)/3
    for k in [0,1]:
        lhs=U@(h+k*q*w/3)+h@H@x-h@G@h-k*Y@w/3
        rhs=(1-w@T@w if k else 1+a@w)/3
        assert abs(lhs-rhs)<4e-13
print('All spin checks passed')

# Short decomposition of an arbitrary two-qubit state in the reduction ball.
def correlate(T):
    return sum(T[i,j]*np.kron(sig[j],sig[i]) for i in range(3) for j in range(3))
def density(v):
    return (np.eye(2)+spin(v))/2
def basis_reduction(rho,rk):
    delta=rho-np.eye(4)/4
    radius=max(abs(eigvalsh(delta)))
    if radius<1e-14:
        assert rk==0
        return
    scale=4*radius
    assert scale<=1+1e-11
    sign=1
    boundary=np.eye(4)/4+delta/scale
    if eigvalsh(boundary)[0]>1e-11:
        sign=-1
        boundary=np.eye(4)/2-boundary
    val,Q0=np.linalg.eigh(boundary)
    assert abs(val[0])<1e-10
    U,r,Vh=np.linalg.svd(Q0[:,0].reshape((2,2)))
    W=np.kron(U,Vh.T)
    zstate=adj(W)@boundary@W
    T=np.array([[np.trace(np.kron(sig[j],sig[i])@zstate).real
                 for j in range(3)] for i in range(3)])
    c=r[0]**2-r[1]**2
    if r[1]<1e-9:
        assert rk<=1 and norm(zstate[:2,2:])<2e-9
        return
    s=2*r[0]*r[1]
    D1=np.diag([s,-s,s*s])
    S=-np.linalg.solve(D1,T)
    assert norm(S-S.T)<1e-8
    weights,axes=np.linalg.eigh(S)
    assert min(weights)>-1e-8
    rebuilt=0.
    count=0
    for eig,n in zip(weights,axes.T):
        if eig<1e-9: continue
        count+=1
        for axis in [n,-n]:
            m=-np.array([0.,0.,c])-D1@axis/(1+c*axis[2])
            assert abs(norm(m)-1)<1e-8
            rebuilt+=eig*(1-(c*axis[2])**2)/2*np.kron(density(axis),density(sign*scale*m))
    assert count==rk and norm(W@rebuilt@adj(W)-rho)<5e-8

for rk in range(4):
    for _ in range(80):
        P=np.linalg.qr(rng.normal(size=(3,3)))[0]
        Q0=np.linalg.qr(rng.normal(size=(3,3)))[0]
        T=P[:,:rk]@Q0[:,:rk].T
        Y=np.kron(np.eye(2),spin(rng.normal(size=3)))+correlate(T)
        Y=Y/max(abs(eigvalsh(Y)))
        basis_reduction((np.eye(4)+rng.uniform(.1,1.)*Y)/4,rk)
basis_reduction(np.diag([0,.5,.25,.25]),1)
basis_reduction(np.eye(4)/4,0)
print('Binary helper-message decomposition checks passed')
