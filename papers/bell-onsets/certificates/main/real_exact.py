"""Independent degree-four verification of the coefficient and the real completion."""
if not __debug__: raise RuntimeError("enable assertions")
import numpy as np
from flint import fmpq_poly as Poly,fmpq_mat as M, fmpq,arb,ctx
from itertools import product
from pathlib import Path
ctx.prec=500
u=(arb(1)+arb(17).sqrt())/2
mst=(u+(u**2-4).sqrt())/2
p=Poly([1,-1,-2,-1,1])
class K:
 def __init__(self,v=0):
  self.p=v.p if isinstance(v,K) else Poly(v)%p
 def __add__(self,b):
  return K(self.p+K(b).p)
 __radd__=__add__
 def __sub__(self,b):return K(self.p-K(b).p)
 def __rsub__(self,b):return K(K(b).p-self.p)
 def __neg__(self):return K(-self.p)
 def __mul__(self,b):
  if hasattr(b,'shape'):return NotImplemented
  return K(self.p*K(b).p)
 __rmul__=__mul__
 def __pow__(self,j):
  if j<0:return (1/self)**(-j)
  return K(self.p**j)
 def __truediv__(self,b):
  g,a,b=K(b).p.xgcd(p)
  assert g==1
  return K(self.p*a)
 def __rtruediv__(self,b):return K(b)/self
 def __eq__(self,b):return self.p==K(b).p
 def __bool__(self):return bool(self.p)
 def num(self):return sum(arb(a)*mst**j for j,a in enumerate(self.p))
 def __repr__(self):return str(self.p)
m=K([0,1]);n=1+m*m
arr=np.vectorize(K,otypes=[object])
eye=lambda j:arr(np.eye(j,dtype=int).tolist())
def solve(A,B):
 A,B=arr(A),arr(B)
 r,c=B.shape;assert A.shape==(r,r)
 def parts(x):return [x.p[j]for j in range(4)]
 def row(a):
  G=[parts(x*m**j)for x in a for j in range(4)]
  return list(map(list,zip(*G)))
 M0=M(sum([row(a) for a in A],[]))
 M1=M(sum([list(map(list,zip(*[parts(x) for x in a])))for a in B],[]))
 M2=M0.solve(M1,algorithm='dixon')
 return np.array([[K([M2[4*i+z,j]for z in range(4)])for j in range(c)]for i in range(r)])
def inv(A):return solve(A,eye(len(A)))
def kron(A,B,D):return np.kron(np.kron(A,B),D)
h,f,z,g=arr([[m,1],[1,-m],[m,-1],[-1,-m]])
I=eye(2);Z=arr([[1,0],[0,-1]])
A=arr([h,f,h]).T;C=arr([z,g,z]).T
D=arr([h,f,z,g]).T;Dm=arr([h,f,-z,-g]).T
triples=list(product(range(3),range(3),range(4)))
parities=[((a==0)^(d==0),(b==0)^(d==2))for a,b,d in triples]
cen=[j for j in range(36) if not any(parities[j])]
W=kron(A,C,D)[:,cen]
zero=0*h
alpha=K(1)/10
dA=arr([-f-h*alpha,zero,zero]).T;dC=arr([g-z*alpha,zero,zero]).T
dD=arr([h*alpha,h,z*alpha,-z]).T
W1=(kron(dA,C,D)+kron(A,dC,D)+kron(A,C,dD))[:,cen]
V=arr([kron(x,z,f)+kron(h,s*Z@x,g)for s in [1,-1] for x in I]).T
J=W.T@V
assert (J.T@J==2*n**3*(V.T@V)).all()
Q0=(W.T@W)/(2*n**3)
L=kron(Z,I,I)+kron(I,Z,I)
L2=np.diag(arr([1,1,0,0,0,0,3,3]))
Q1=(W1.T@W+W.T@W1-W.T@L@W)/(2*n**3)
Q2=(W.T@L2@W-W1.T@L@W-W.T@L@W1+W1.T@W1)/(2*n**3)
R0=eye(12)-Q0
assert not np.any(R0@J)
P=J@inv(J.T@J)@J.T; assert (P@P==P).all()
Rp=inv(R0+P)-P
U=arr([[2-m,1,0,0],[0,0,m,2*m-1]])
M1=-J.T@Q1@J/(2*n**3)
assert not np.any(U@M1)
chi=U@J.T
G=U@V.T@L@V@U.T
la=-G[0,0]/G[1,1]
def mean(M):return M[0,0]+la*M[1,1]
C0=mean(chi@chi.T)
B=mean(chi@Q2@chi.T)/C0
S=mean(chi@Q1@Rp@Q1@chi.T)/C0
d=8*(m*(m-2)+la*(2*m-1))*(4*m**3-3*m**2-4*m-1)*(2*n**3)/C0
coef=d*d/(16*(B+S))*((n*n)/(4*m))**2
for x in ['la','B','S','d','coef']:print(x,globals()[x],globals()[x].num().str(50),flush=True)
assert arb('0.0574232504061302541151608828416')<coef.num()<arb('0.0574232504061302541151608828418')
la_expected=1/m
r=m+1/m
ht=2*r-1
assert ht**2==17
assert la_expected==la
assert B==(15*ht-35)/16
assert S==(61*ht-185)/16
dc=d*n*n/(4*m)
assert dc==(17-3*ht)/2
print("squared", dc**2)
assert coef==(697*ht-2159)/12448
print("exact Kc identity confirmed")

keys={}; representatives=[]
for j0,a0 in enumerate(triples):
 for k0,b0 in enumerate(triples):
  if parities[j0]!=parities[k0]:continue
  key=tuple(tuple(sorted(pair)) for pair in zip(a0,b0))
  if key not in keys:keys[key]=len(keys);representatives.append([j0,k0])
assert len(keys)==116
assert len({tuple((2,2) if j<2 and a==(0,0) else a for j,a in enumerate(k))for k in keys})==73
ix=np.array(representatives).T
def mom(T):return T[ix[0],ix[1]]
def centr(T):return T[np.array([[keys[tuple(tuple(sorted((a,b))) for a,b in zip(triples[j],triples[k]))] for k in cen]for j in cen])]
def gram(A):return A.T@A
def dg(A,dA):return dA.T@A+A.T@dA-A.T@Z@A
gram0=gram(A),gram(C),gram(D)
gradd=dg(A,dA),dg(C,dC),D.T@dD+dD.T@D
R1=-mom(sum(kron(*(gram0[:j]+(gradd[j],)+gram0[j+1:])) for j in range(3)))/(n**3)
R0mom=mom(kron(gram(A),gram(C),gram(Dm)))/(n**3)
assert (centr(R1)==-2*Q1).all() and (centr(R0mom)==2*R0).all()
H0=chi@centr(R1)@Rp/2
assert (H0@centr(R0mom)==chi@centr(R1)).all()
grid=arr([[1,-1],[1,2],[2,1]])
weights=kron(*[arr([4,1,1])/9]*3)
lift=lambda a:arr([a[1],a[0],a[1]])
def project(t):return t[ix[0]]*t[ix[1]]
def vary(t,dt):return t[ix[0]]*dt[ix[1]]+t[ix[1]]*dt[ix[0]]
X=[];L0=[];N0=[];B0=[]
for a,b,d in product(grid,repeat=3):
 x,y,w=lift(a),lift(b),Dm.T@d
 T=kron(x,y,w);P=arr([kron(x,y,w0) for w0 in D]).T
 K0=P@inv(chi@P[cen])
 assert not np.any(chi@T[cen])
 X.append(project(T)/n)
 B0.append(vary(T,K0@H0@T[cen])/n)
 for col,dt in [(L0,kron(eye(3)[0],y,w)),(N0,kron(x,eye(3)[0],w))]:
  col.append(vary(T,dt-K0@chi@dt[cen])/n)
assert (arr(X).T@weights==R0mom).all()
idx=[23,40,13,26,41,14,16,49,5,42,20,50,17,12,39,8,31,11,48,15,38,53,32,10,2,33,9,47,30,29]
DD=[(L0+N0)[j]for j in idx]
QQ=[]
for line in (Path(__file__).resolve().parents[1]/'real'/'rays.txt').read_text().splitlines():
 *v,j,k=map(int,line.split())
 v=arr(v)/1000
 def psi(V):return kron(V[:3],V[3:6],V[6:])
 Q0=psi(v)
 deriv=arr([psi(v+eye(10)[q])-Q0 for q in [j,k]]).T
 v[[j,k]]-=inv(chi@deriv[cen])@chi@Q0[cen]
 Q=psi(v)
 assert not np.any(chi@Q[cen])
 QQ.append(project(Q))
T0=arr([np.delete((chi@centr(b)).flatten(),7) for b in eye(116)])
full=np.column_stack((arr(X+DD+QQ).T,T0))
rhs=R1-arr(B0).T@weights
assert not np.any(T0.T@full[:,:93]) and not np.any(T0.T@rhs)
print("Verified all tangent annihilations exactly.",flush=True)
ans=solve(full,rhs.reshape(-1,1)).flatten()
assert not np.any(ans[93:])
assert (full@ans==rhs).all()
print("Full rank 116 over degree-four field, exact final solution.",flush=True)
print('max coefficient denominator bits',max(x.p.denom().bit_length() for x in ans))
assert all(arb('0.00052')<x.num()<25 for x in ans[57:93])
print("Weight bounds exact and Arb",min(x.num()for x in ans[57:93]),max(x.num()for x in ans[57:93]))
