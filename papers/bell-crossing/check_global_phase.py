"""Algebraic checks for phases.tex with NumPy."""
import numpy as np
from numpy.linalg import inv,det,norm
rng=np.random.default_rng(122665)
I=np.eye(2)
s=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def dagger(x):return x.conj().swapaxes(-1,-2)
def tau(x):return np.trace(x,axis1=-1,axis2=-2).real/2
def w(x):return tau(dagger(x)@x)
J=np.array([[0,1],[-1,0]])
def q(x):return (x-J@x.conj()@J)/2
def check(x,y):np.testing.assert_allclose(x,y,rtol=1e-7,atol=2e-7)
def spin(v):return np.einsum('...a,aij->...ij',v,s)
def quat_lift(K):return np.concatenate([q(K),q(-1j*K)],axis=-2)
def trial(N):
 x=rng.uniform(0,.95,(N,4,1))*rng.normal(size=(N,4,3))
 x=x/np.maximum(1,norm(x,axis=-1,keepdims=True)/.95)
 a=(1-norm(x,axis=-1)**2)**-.5
 K=a[...,None,None]*(I+spin(x))
 g=rng.normal(size=(N,3))*3
 d=norm(g,axis=-1); gamma=np.sqrt(1+d*d)
 G=gamma[:,None,None]*I+spin(g)
 M=inv(G+I)*np.sqrt(2*(gamma+1))[:,None,None]
 check(M@M,inv(G))
 n=w(K);m=tau(K@G[:,None]@K)
 z=quat_lift(K)
 def pair(i,j):
  b=a[:,i]*a[:,j]*norm(x[:,i]-x[:,j],axis=-1)
  R=q(K[:,i]@G@K[:,j])
  check(b*b,m[:,i]*m[:,j]-w(R))
  L=z[:,i]@R@dagger(z[:,j])
  extra=np.sqrt(n[:,i]*n[:,j])*b
  check(w(L)+extra**2,n[:,i]*n[:,j]*m[:,i]*m[:,j])
  assert np.min(L[:,0,0].real+extra*d/6-np.sqrt(1+d*d/18))>=-1e-9
  return L,R
 L1,R1=pair(1,2); L2,R2=pair(3,0)
 disc=tau(q(K[:,0]@K[:,1])@R1@q(K[:,2]@K[:,3])@R2)
 check(tau(L1@L2),disc)
 A,D,C,B=(K[:,i] for i in range(4))
 def trans(x):return x.swapaxes(-1,-2)
 u=[A,-trans(inv(C)@M),C,trans(inv(A)@M)]
 v=[D,trans(inv(D)@M),B,trans(inv(B)@M)]
 Y=[q(dagger(y)@t) for y,t in zip(u,v)]
 check(disc,-tau(Y[0]@trans(Y[1])@Y[2]@trans(Y[3])))
 product=np.sqrt((n*m).prod(axis=1))
 check(product,np.sqrt((w(np.array(u))*w(np.array(v))).prod(axis=0)))
 assert np.min(product+disc)>=2-1e-8
 return np.min(product+disc)
if __name__=='__main__':
 print('minimum over 10000 trials',trial(10000))
