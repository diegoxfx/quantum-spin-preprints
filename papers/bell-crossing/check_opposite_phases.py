"""Regression tests of the opposite predictions in Section 16."""
from itertools import product
from fractions import Fraction as F
import numpy as np

rng=np.random.default_rng(20261215)
I=np.eye(2)
adj=lambda x:x.conj().T
tau=lambda x:np.trace(x)/2
w=lambda x:tau(adj(x)@x).real
inv=np.linalg.inv
det=np.linalg.det
def q(x,phase=1):
    return (x+phase*adj(tau(x)*2*I-x))/2
def sl():
    k=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
    return k/np.sqrt(det(k))
def close(x,y):
    np.testing.assert_allclose(x,y,rtol=1e-7,atol=1e-7)
def check():
    ks=[sl() for i in range(4)]
    k1,k2,k3,k4=ks
    M=sl()
    H=M@adj(M)
    A=[k1,(inv(k1)@M).T,k3,-(inv(k3)@M).T]
    B=[k2,(inv(k4)@M).T,k4,(inv(k2)@M).T]
    scales=np.exp(0.2*rng.normal(size=8)+1j*rng.normal(size=8))
    scales[-1]=np.prod(scales[:4])/np.prod(scales[4:7])
    for i in range(4):
        r=np.sqrt(2/(w(A[i])*abs(scales[i])**2+w(B[i])*abs(scales[i+4])**2))
        A[i]=A[i]*(r*scales[i])
        B[i]=B[i]*(r*scales[i+4])
    X=[adj(x)@y for x,y in zip(A,B)]
    phase=[det(x)/abs(det(x)) for x in X]
    scale=np.prod([abs(det(x))**.5 for x in X])
    T=tau(q(X[0],phase[0])@X[3].T@q(X[2],phase[2])@X[1].T).real/scale
    L=np.sqrt(w(A[0])*w(B[0])*w(A[2])*w(B[2])*w(X[3])*w(X[1]))/scale
    Z=[inv(k@adj(k)) for k in ks]
    D=lambda i,j:np.block([[H,H@Z[j]],[Z[i]@H,Z[i]@H@Z[j]]])/2
    U,V=adj(D(1,2)),D(3,0)
    close(L,np.sqrt(w(U)*w(V)))
    close(-T,tau(adj(U)@V).real)
    a=w(H)
    E=np.block([[H,I],[I,H/a]])/np.sqrt(a+2+1/a)
    close(w(E),1)
    for W in [U,V]:
        assert tau(adj(W)@E).real>=np.sqrt(a+2+1/a)/2-1e-8
    assert L-T>=(a+2+1/a)/2-1e-8
def tree(t):
    success=F()
    for s,c,u,v,r,z,b,y in product([-1,1],repeat=8):
        if s*c*r*b!= -1 or s*c*z*y!= -1:continue
        mass=(1+t*u*r)*(1+t*v*b)/256
        success+=mass
        O=np.diag([r,z])
        P=np.diag([b,y])
        close(s*c*O@P,-I)
        if s*c*u*v==-1 and r==u:
            close(tau(s*I@np.diag([float(t)*v,0])@ (c*I)@O),-float(t)/2)
    assert success==F(1,4)
for _ in range(300):check()
for t in [F(1,7),F(1,2),F(7,8)]:tree(t)
print('300 complex leaves and 3 exact tree weights checked.')
