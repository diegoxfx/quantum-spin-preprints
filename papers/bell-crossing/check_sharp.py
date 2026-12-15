"""Check determinant, projection, magic-basis and contraction identities."""
import numpy as np
rng=np.random.default_rng(61215)
J=np.array([[0.,1.],[-1.,0.]])
Z=np.diag([1.,-1.]);X0=np.array([[0.,1.],[1.,0.]])
Q=np.stack([np.eye(2),1j*Z,1j*X0,J]).reshape(4,4).T/np.sqrt(2)
I=np.eye(4)
assert np.allclose(Q.T@np.kron(J,J)@Q,I)
def swap(H):return H.reshape(2,2,2,2).swapaxes(1,3).reshape(4,4)
def ac(H):return H.reshape(2,2,2,2).swapaxes(1,2).reshape(4,4)
def n2(A):return np.vdot(A,A).real
def n(A):return np.linalg.norm(A)
def check(M,N,L,S):
 M,N,L,S=[A/n(A) for A in [M,N,L,S]]
 f,g=rng.uniform(.1,2,2)
 M*=f;N*=f;L*=g;S*=g
 m=np.outer(M,N);p=swap(np.outer(L,S));V=m+p
 d=sum(abs(np.linalg.det(E))**2 for E in [M,N,L,S])
 a=np.linalg.det(M)*np.linalg.det(N);b=np.linalg.det(L)*np.linalg.det(S)
 H=Q.conj().T@ac(m)@Q.conj();G=Q.conj().T@ac(p)@Q.conj();X=H+G
 h=a+b;z=h+np.trace(H@G.T)
 K=sum(n2(Y@A.conj().ravel())/n2(A) for Y,A in [(V,N),(V.T,M),(swap(V),S),(swap(V).T,L)])
 c1=n(M.T@J@L);c2=n(N.T@J@S)
 c3=n(M@J@S.T);c4=n(N@J@L.T)
 q=c1*c1+c2*c2+c3*c3+c4*c4
 assert abs(X[0,0]-np.trace(V)/2)<1e-10
 assert n(H@H.T-a*I)+n(G@G.T-b*I)<1e-10
 assert abs(np.linalg.det(H)-a*a)+abs(np.linalg.det(G)+b*b)<1e-10
 assert abs(np.trace(X@X.T)-2*(h+z))<1e-10
 assert abs(n(H.T@G)-c1*c2)+abs(n(H@G.T)-c3*c4)<1e-10
 assert abs(2*h-X[0,0]**2)<=n2(X)-abs(X[0,0])**2+1e-10
 for Y in [X,X.T]:
  assert np.linalg.svd(Y@Y.T-z*I,compute_uv=False)[2]<1e-10
  assert abs(n(Y@Y.T-z*I)-n(Y@Y.T-h*I))<1e-10
 assert 4*n2(V)-K>=d+q-1e-10
 assert 4*abs(X[0,0])**2<=n2(X)+2*abs(h)+n(X@X.T-z*I)+n(X.T@X-z*I)+1e-10
 assert K<=5*n2(V)-4*abs(X[0,0])**2+1e-10
for k in range(3000):
 r=rng.normal(size=(4,2,2))+1j*rng.normal(size=(4,2,2))
 r[:k%5,:,1]=0
 check(*r)
for k in range(200):
 u=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
 check(u,J.T@u@J,u@J,J@u)
 check(*[np.diag([1.,0.]) for _ in range(4)])
print('3400 checks passed')
