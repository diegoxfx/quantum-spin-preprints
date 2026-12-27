"""Exact polynomial checker for the four-site general contact near sum(mu_i)=4."""
from itertools import product,combinations,combinations_with_replacement
from math import prod
from collections import defaultdict
from flint import fmpz_mpoly_ctx,fmpz_mat
from pathlib import Path
import json
R=range(4)
def tri(d):
 for j in range(d):
  for i in range(j+1):yield i,j
def rot(a,k):return a[k:]+a[:k]
def blocks():
 seen=set()
 for tail in product((-1,1),repeat=3):
  sg=(1,)+tail
  top=tuple(2 if x==1 else 3 for x in sg)
  bot=tuple(5-x for x in top)
  def charge(w):
   return tuple(sg[i]*(w[i]==2)+sg[i-1]*(w[i-1]==3)for i in R)
  assert charge(top)==charge(bot)
  groups=defaultdict(list)
  for w in product(R,repeat=4):
   if 1 in w:groups[charge(w)].append(((1,w),))
  groups[charge(top)].append(((1,top),(-1,bot)))
  for ch,W in groups.items():
   orb=min((tuple(sg[k]*x for x in rot(sg,k)),tuple(sg[k]*x for x in rot(ch,k)))for k in R)
   if orb not in seen:
    seen.add(orb)
    yield sg,W
def matrix(j,x,t,s,g,p,q,w,v=0):
 # Twice the local matrix, w = twice M_uv. v = U_12 on a hit.
 return [[4*x+2*s,2*(g+j*t),-v, v],
         [2*(g-j*t),2*s,-v,-v],
         [-v,-v,p,w],
         [v,-v,w,q]]
def gram(mats,s0):
 cache={}
 def entry(a,b,sg):
  key=tuple((a[i],b[i]) if sg[i]==1 else (b[i],a[i]) for i in R)
  k=min(rot(key,r) for r in R)
  if k not in cache:
   cache[k]=sum(prod(mats[i][a0][b0] for i,(a0,b0) in enumerate(rot(k,r)))for r in R)
  return cache[k]
 for sg,W in blocks():
  yield len(W),[sum(u*v*entry(a,b,sg) for u,a in W[i] for v,b in W[k])*(1 if i==k else 2) for i,k in tri(len(W))]
 for pick in [(0,),(0,1),(0,2),(0,1,2),(0,1,2,3)]:
  yield 1,[sum(prod(2*s0[(i+r)%4][int(i in pick)] for i in R) for r in R)]
def hit():
 ctx=fmpz_mpoly_ctx.get(tuple('jxyzabcdefghi'))
 j,x,y,z,*a=ctx.gens()
 def conj(q):return q.compose(-j,x,y,z,*a)
 def real(q):return (q%(j*j+1)).subs({'j':0})
 W=[(v,a[3*i],a[3*i+1]+j*a[3*i+2]) for i,v in enumerate((x,y,z))]
 rel=[v*v+sum(w*w for w in a[3*i:3*i+3])-1 for i,v in enumerate((x,y,z))]
 def reduce(q):
  q=real(q)
  for p in rel:q=q%p
  return q
 Z=ctx.constant(1);V=ctx.constant(0)
 for v,t,w in W:Z,V=Z*(v+j*t)-V*conj(w),Z*w+V*(v-j*t)
 W.append((-real(Z),real(-j*Z),V%(j*j+1)))
 M=[]
 for v,t,w in W:
  A=matrix(j,v,t,1-v,0,1,1,v-j*t,w)
  A[2][0]=A[2][1]=A[3][1]=-conj(w)
  A[3][0]=conj(w);A[3][2]=v+j*t
  M.append(A)
 for d,B in gram(M,[(1,1-v)for v,t,w in W]):
  yield d,list(map(reduce,B))
 for jump in (1,2):
  rows=[]
  for k in R:
   v,t,p=W[k];u,r,q=W[(k+jump)%4];b=p*conj(q)
   rows.append([[ (1-v)*(1-u),2*t*r,2*real(b)],
                [2*t,2*r,2*t*u,2*v*r,2*real(-j*b)],
                [2*p,2*q,2*p*u,2*q*v,2*j*t*q,2*j*r*p],[2*p*q]])
  for ix,d in enumerate((3,5,6,1)):
   yield d,[-4*(1 if l==m else 2)*reduce(sum(conj(row[ix][l])*row[ix][m] for row in rows)) for l,m in tri(d)]
 yield 0,[ctx.constant(-256)]


fields='hs gab pP fF uU wW'.replace(' ','')
def inp():
 names=['j','N','t']+[c+str(i) for c in fields for i in R]
 ctx=fmpz_mpoly_ctx.get(tuple(names))
 j,N,t,*vec=ctx.gens()
 h,s,g,a,b,p,P,f,F,u,U,w,W=[vec[k:k+4] for k in range(0,len(vec),4)]
 def conj(q):return q.compose(-j,*ctx.gens()[1:23],*P,*p,*F,*f,*U,*u,*W,*w)
 def real(q):return (q+conj(q))%(j*j+1)  # Twice the real part in inp()
 def subst(q):return q
 def cyc(q):
  return subst(sum(q.compose(*ctx.gens()[:3],*sum((rot(vec[k:k+4],i)for k in range(0,len(vec),4)),[])) for i in R))
 x=[20*(N+h[i])-3*s[i]for i in R]
 s=[20*r for r in s];t=20*t;g=[20*r for r in g]
 D=[40*N-x[i]-s[i] for i in R]
 mu=[D[i]-10*(a[i]+b[i]) for i in R]
 c=[40*N-D[i]-g[i]-mu[i] for i in R]
 d=[40*N-D[i]+g[i]-mu[i] for i in R]
 M=[];X=[]
 for i in R:
  pi=20*p[i];fi=20*f[i];vi=4*u[i];wi=20*w[i]
  A=matrix(j,x[i],t,s[i],g[i],mu[i]+20*a[i],mu[i]+20*b[i],wi)
  A[0][2]=2*pi+fi;A[1][2]=fi;A[0][3]=-4*vi;A[1][3]=-6*vi
  for l,k in tri(4):
   if l!=k:A[k][l]=conj(A[l][k])
  M.append(A)
  X.append([[x[i]+j*t,vi],[conj(pi+fi),wi]])
 for dim,B in gram(M,list(zip(mu,s))):
  yield dim,[subst(real(q))for q in B]
 for dim in [3,5,6,1]*2:yield dim,[ctx.constant(0) for _ in tri(dim)]
 H=4*(20*N)**4-real(sum(prod(X[i][idx[i]][idx[(i+1)%4]]for i in R)for idx in product((0,1),repeat=4)))
 fixed=2*(20*N)**4-prod(20*(N+y)for y in h)-prod(20*(N-y)for y in h)
 for k in (1,2,3):
  for q in [s[k],20*a[k],20*b[k],c[k],d[k]]:
   yield 1,[32*cyc(s[0]*q*(20*N)**2)]
 yield 1,[128*t*t*(20*N)**2]
 yield 0,[-64*subst(H-2*fixed)]
def verify():
 data=json.loads(Path(__file__).with_name('high.json').read_text())
 v=[q*data['den'] for q in data['base']]
 for i,q in data['fix']:v[i]+=q
 den=v.pop()
 assert den>0 and all(type(x)==int for x in v+[den])
 H=list(hit());I=list(inp())
 assert [d for d,b in H[:-1]]==[d for d,b in I[:len(H)-1]]
 for tag,X in [('hit',H),('input',I)]:
  total=den*X[-1][1][0];k=0
  for d,terms in X[:-1]:
   assert d>0 and len(terms)==d*(d+1)//2
   A=fmpz_mat(d,d)
   for (i,l),q in zip(tri(d),terms):
    A[i,l]=A[l,i]=v[k]
    total+=q*v[k];k+=1
   if tag=='input':assert all(x>0 for x in (-A).charpoly().coeffs()),(k,d)
  if tag=='hit':assert not total
  else:assert k==len(v)
  print(tag,k,'OK')
 return total,den,v[-16:]
from fractions import Fraction as F
from itertools import combinations_with_replacement
from functools import lru_cache
atoms=[(k,)for k in range(5)]+[(5+i,9+j) for i in R for j in R if i!=j]+[(5+i,5+j)for i,j in combinations(R,2)]
def factors(k):
 # 0..3 h, 4 t, 5..8 sqrt s, 9..12 sqrt d
 var=[]
 for i,r in enumerate(k):
  if not r:continue
  if i<=1:continue
  if i==2:var.extend([[(1,(4,))]]*r);continue
  assert i>=3
  j=(i-3)%4;z=fields[(i-3)//4].lower();s0=5+j;d0=9+j
  q={'h':[(1,(j,))],'s':[(1,(s0,s0))],'a':[(4,(d0,d0))],'b':[(4,(d0,d0))],
     'u':[(F(6,5),(s0,)),(2,(d0,d0))],'g':[(F(10,7),(s0,)),(2,(d0,d0))],
     'p':[(2,(d0,d0))],'f':[(F(10,7),(s0,))],'w':[(F(101,100),())]}[z]
  var.extend([q]*r)
 for choices in product(*var):
  yield prod(c for c,v in choices),tuple(sorted(sum((v for c,v in choices),())))
@lru_cache(None)
def options(facs):
 A=[]
 for j,a in enumerate(atoms):
  s=list(facs)
  if not set(a)<=set(s):continue
  for i in a:s.remove(i)
  for k in range(j,len(atoms)):
   b=atoms[k]
   if not set(b)<=set(s):continue
   t=s.copy()
   for i in b:t.remove(i)
   if t:A.append((j,k,tuple(t)))
 return A
def verify_bound(total,den,v,m):
 assert m>=20
 wt=[F(2,m*m)]*4+[F(4,5*m)]+[F(11,10*m)]*4+[F(1,m)]*4
 g=[F(99,100)]*4+[F(v[-1],den)]
 for i,j in atoms[5:]:
  if j>=9:
   k=5*((j-i)%4-1)
   g.append(F(min(v[k+1:k+5]),den))
  else:
   g.append(F(v[5*(j-i-1)]+v[5*(3-j+i)],4*den))
 n=len(atoms)
 A=[[F(0)]*n for i in range(n)]
 for j in range(n):A[j][j]=g[j]
 for k,c in total.terms():
  best=None
  for cost,facs in factors(k):
   for i,j,t in options(facs):
    B=cost*prod(wt[y]for y in t)
    key=((4 if i==j else 1)*B*B/(g[i]*g[j]),i,j,B)
    if best is None or key<best:best=key
  assert best,k
  _,i,j,b=best
  x=F(abs(int(c)),2*den*128*20**4)*b
  A[i][j]-=x;A[j][i]-=x
 from math import lcm
 scale=lcm(*(x.denominator for row in A for x in row))
 Z=fmpz_mat([[int(t*scale)for t in row]for row in A])
 return all(x>0 for x in (-Z).charpoly().coeffs())

if __name__=='__main__':
 if not __debug__:raise RuntimeError('Run without -O')
 assert verify_bound(*verify(),20)
 print('Residual dominated for sum(1-mu) <= 1/400')
