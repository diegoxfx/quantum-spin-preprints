import numpy as np
rng=np.random.default_rng(73119)
ps=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]], [[1,0],[0,-1]]])
def herm(n):
 z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
 return z+z.T.conj()
def rand(n):
 z=herm(n)
 a=z@z
 return a/np.trace(a)
def root(a):
 e,u=np.linalg.eigh(a);return (u*np.sqrt(e))@u.conj().T
def coeff(a):
 z=a.reshape(d,2,d,2)
 return z.trace(axis1=1,axis2=3),np.einsum('iajb,kba->kij',z,ps)
def measure(a,p):
 c,k=coeff(a)
 return np.trace(c@p).real,np.trace(k@p,axis1=1,axis2=2).real
def random_effects(n):
 m=rand(n)
 return np.linalg.qr(m)[0]
def G(a,b,h):
 m=np.kron(root(a),root(b));z=m@np.kron(h,np.eye(4)).reshape(d,d,2,2,d,d,2,2).transpose(0,2,1,3,4,6,5,7).reshape(4*d*d,-1)@Q@m
 return 2*np.trace(z).real-np.abs(np.linalg.eigvalsh(z)).sum()
count=0
for d in range(2,7):
 idx=np.arange((2*d)**2).reshape(d,2,d,2)
 Q=np.eye(4*d**2)[idx.transpose(0,3,2,1).ravel()]
 h=np.eye(d*d)-np.eye(d*d)[np.arange(d*d).reshape(d,d).T.ravel()]/2
 for rep in range(20):
  C=rand(d)+np.eye(d);C/=np.trace(C)
  b=rand(2*d)
  e=random_effects(d)
  P=[e[:,i:i+2]@e[:,i:i+2].conj().T for i in range(0,d,2)]
  K=np.array([herm(d) for _ in range(3)])
  K-=np.trace(K,axis1=1,axis2=2)[:,None,None]*np.eye(d)/d
  if rep%2: K=sum(p@K@p for p in P)
  z=sum(np.kron(k,s) for k,s in zip(K,ps))
  a=(np.kron(C,np.eye(2))+.9*np.linalg.eigvalsh(C)[0]*z/np.linalg.norm(z,2))/2
  D,N=coeff(b);C,K=coeff(a)
  RHS=0
  for p in P:
   c,k=measure(a,p);g,l=measure(b,p)
   RHS+=k@k/c+l@l/g-4*k@l
   assert 8*G(a,b,np.kron(p,p)@h)+1e-9>=c*g*np.linalg.norm(k/c+l/g)**2
  RHS-=4*np.trace((K-sum(p@K@p for p in P))@N,axis1=1,axis2=2).sum().real
  assert 8*G(a,b,h)+1e-9>=RHS
  if rep%2: assert RHS>=-1e-9
  count+=1
print('OK',count)
