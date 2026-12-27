"""Interval-enclosed solutions at the diagonal-label algebraic contact."""
from diag_base import *
from itertools import combinations_with_replacement
from flint import fmpq
import json
from time import perf_counter
ranges=[(-10,7),(7,10)]
ranks=[520,526]
info=here/'diag_indices.json'
def contact(r):
 m,v,a,b,p,q=r[:6]
 d=a*a+1+b*b+2*a
 return (m,(a*a-1-b*b)/d,0,2*a*b/d,1/v,0,0,0,1,p,0,0,q)
def edge(r,k):
 m=r[0];X,Y=rays(r)[(0 if k==0 else 2):][:2]
 L=(-X*Y).sqrt()
 z4=L*(1-m/X)/m**2 if k==0 else m*(m-Y)/L
 return (m,(1-L*L)/(1+L*L),0,2*L/(1+L*L),0,0,0,0,1,0,0,0,z4)
def mv(pt,key):
 a=1
 for x,j in zip(pt,key):
  if j:
   if type(x)==int and x==0:return 0
   a*=x**int(j)
 return a
def value(p,r,k):
 X=contact(r) if k==0 else edge(r,k-1)
 if k==0:return sum(int(v)*mv(X,j)for j,v in p.to_dict().items())
 uv=[(0,0),(0,2),(2,0),(1,1)][k-1]
 return sum(int(v)*mv(X,j[:4]+(0,0)+j[6:])for j,v in p.to_dict().items()if j[4:6]==uv)
def allowed(group,mode):
 l=group%4;d=(group//4)%2
 if l in [0,3]:return ([0] if not mode else [])+([1,2,3]if not d else [])
 return [4] if d else []
def compression(j,G,mode,pivot=None):
 r=root()
 rows=allowed(j,mode)
 if not rows:return np.eye(len(G),dtype=int).astype(object)
 A=[[value(p,r,k)for p in G]for k in rows]
 if pivot is None:
  from scipy.linalg import qr
  T=np.array(A,float)
  return qr(T/np.linalg.norm(T,axis=1)[:,None],mode='economic',pivoting=True)[2][:len(rows)].tolist()
 assert len(set(pivot))==len(rows)and all(0<=v<len(G)for v in pivot)
 rest=[i for i in range(len(G))if i not in pivot]
 R=arb_mat([[row[i]for i in rest]for row in A])
 P=arb_mat([[row[i]for i in pivot]for row in A])
 D=np.eye(len(G),dtype=int).astype(object)[:,rest]
 D[pivot]=(-P.solve(R)).tolist()
 return D
def shapes():
 base,*_=raw()
 return base+base[8:]
def tri(n):return n*(n+1)//2
def tri_indices(d):
 return [(i,j)for i in range(d)for j in range(i+1)]
def lift(E):
 n,r=E.shape
 return [[E[i,a]*E[j,b]+(0 if a==b else E[j,a]*E[i,b]) for a,b in tri_indices(r)]for i,j in tri_indices(n)]
def pointmode(mode):
 lo,hi=ranges[mode]
 return [fmpq(-lo*hi,100),fmpq(lo+hi,10),-1]
def monomials():
 return list(raw()[1].keys())
def derivative_points(mode):
 x0=root();z=[x0[0]]+[0]*12
 z[4]=z[8]=1
 def add(pt,l=-1,degree=4):
  for d in [-1,0,1,2,3,4,7,8,9,10,11]:
   if l>=0 and (d in [3,4] or (degree==3 and d>=0)):continue
   yield pt,l,degree,d
 yield from add(z)
 for k in [0,1]:
  X=edge(x0,k)
  m=X[0];y=X[3]/(1+X[1])
  c=(2*k-1)*(m*m-y*y)/(m*m+y*y)
  d=(2*k-1)*(-2*m*y)/(m*m+y*y)
  for l in ([-1]if k==0 else [0,2,4]):
   for a,b in [(0,0),(1,0),(0,1),(2,1)]:
    pt=list(X)
    e,f=c*a-d*b,d*a+c*b
    pt[-4:]=[(a-e)/2,(a+e)/2,(b-f)/2,X[-1]+(b+f)/2]
    yield from add(pt,l)
    if l in (0,2):yield from add(pt,l,3)
 if not mode:yield from add(contact(x0))
def jet(pt,l,degree,d):
 def entry(key):
  k=list(map(int,key))
  if l>=0:
   if (k[3],k[4])!=(l,degree-l):return 0
   k[3]=k[4]=0
  if d<0:return mv(pt[1:],k)
  if not k[d]:return 0
  k[d]-=1
  return (1+k[d])*mv(pt[1:],k)
 return [entry(k) for k in monomials()]
def verified_jets(mode,indices):
 cols,rows=indices
 n=550-ranks[mode]
 assert len(rows)==len(cols)==n
 pts=list(derivative_points(mode))
 assert all(0<=i<len(pts) for i in rows)and all(0<=i<2049 for i in cols)
 G,rawrows,q,U=raw()
 m0=root()[0]
 Q=arb_mat([[arb_poly(list(row[j]))(m0) if j in row else 0 for j in cols]for row in rawrows.values()])
 T=arb_mat([jet(*pts[i])for i in rows])
 assert not (T*Q).det().contains(0)
 print(n,"independent necessary vanishing conditions",flush=True)
def uppers(A):
 return [A[i,j]for i,j in tri_indices(A.shape[0])]
def positive(M):
 # Symmetric LDL with interval pivots
 M=np.array(M,object)
 while len(M):
  assert M[0,0]>0
  M=M[1:,1:]-np.outer(M[1:,0],M[0,1:])/M[0,0]
def expand(mode,datum):
 r=root()
 E=[compression(j,G,mode,datum['p'][j])for j,G in enumerate(shapes())]
 dims=[T.shape[1]for T in E]
 gs,rows,q,nb=raw()
 Z=[];n=0
 for T in E:
  for i,line in enumerate(lift(T)):
   Z.append([(n+k,x)for k,x in enumerate(line)if not (type(x)==int and x==0)])
  n+=tri(T.shape[1])
 assert len(Z)==q+nb
 test=labels(r)
 assert len(test)==12
 ell,W=datum['minor']
 assert len(ell)==len(W)==len(set(ell))==len(set(W))==ranks[mode]
 k0=pointmode(mode)
 ss=datum['x']
 assert n==len(ss) and all(0<=j<n for j in ell)
 x0=[arb(v)/10**14 for v in ss]
 vs=list(rows.values())
 assert all(0<=i<len(vs)for i in W)
 M=[];b=[];index=set(ell)
 for a in W:
  B={};h=0
  for j,t in vs[a].items():
   c=peval(t,r[0])
   if q<=j<q+12:h+=c*test[j-q];continue
   if j>=q+12:
    g,u=divmod(j-q-12,nb)
    j=q+u;c=c*k0[g]
   for i,y in Z[j]:B[i]=B.get(i,0)+c*y
  b.append([-h-sum(x0[j]*y for j,y in B.items())])
  M.append([B.get(i,0)for i in ell])
 M=arb_mat(M)
 delta=M.solve(arb_mat(b))
 assert all(abs(y)<arb('1e-5')for y in delta.entries())
 for i,val in zip(ell,delta.entries()):x0[i]+=val
 full=[];j=0
 for T,r in zip(E,dims):
  H=np.zeros((r,r),object)
  for a,b in tri_indices(r):
   H[a,b]=H[b,a]=x0[j];j+=1
  positive(H)
  full.extend(uppers(T@H@T.T))
 assert j==len(ss) and len(full)==q+nb
 print("Verified reduced solve",mode,n,"entries",dims,flush=True)
 return full,x0,E
def enclosed(mode):
 data=json.loads(info.read_text())[mode]
 verified_jets(mode,data['j'])
 return expand(mode,data)
if __name__=='__main__':
 assert __debug__
 start=perf_counter()
 verify(1,kernel(1))
 for i in range(2):enclosed(i)
 print('Exact-rank tests completed in',round(perf_counter()-start,2),'seconds')
