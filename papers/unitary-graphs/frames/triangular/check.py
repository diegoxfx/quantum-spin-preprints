"""Exact polynomial checker for the four-site diagonal contact."""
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
def inp(sign):
 names=['j','N','t']+[c+str(i) for c in 'hsgrwW' for i in R]
 ctx=fmpz_mpoly_ctx.get(tuple(names))
 j,N,t,*vec=ctx.gens()
 h,s,g,r,w,W=[vec[k:k+4] for k in range(0,len(vec),4)]
 def real(q):return (q%(j*j+1)).subs({'j':0})
 def substitute(q):return q.compose(*ctx.gens()[:3],*vec[:3],-sum(vec[:3]),*vec[4:])
 def cyc(q):
  return substitute(sum(q.compose(*ctx.gens()[:3],*(sum((rot(vec[k:k+4],i) for k in range(0,len(vec),4)),[]))) for i in R))
 # Every local variable has been scaled by 20.
 x=[20*(N+h[i])-3*s[i] for i in R]
 s=[20*b for b in s];t=20*t;g=[20*b for b in g]
 D=[40*N-x[i]-s[i]for i in R]
 y=[2*x[i]+s[i]for i in R]
 M=[]
 for i in R:
  A=matrix(j,x[i],t,s[i],g[i],D[i]+20*r[i],D[i]-20*r[i],20*(w[i]+j*W[i]))
  A[3][2]=20*(w[i]-j*W[i]);M.append(A)
 for d,B in gram(M,list(zip(D,s))):
  yield d,[substitute(real(q)) for q in B]
 for d in [3,5,6,1]*2:yield d,[ctx.constant(0) for _ in tri(d)]
 target=2*(20*N)**4-real(prod(x[i]+j*t for i in R)+prod(20*(w[i]+j*W[i])for i in R))
 h=[20*b for b in h];N=20*N
 L=sign*(sum(D)-5*(N//2))
 factors=[N]+D+y+s+[L]
 # Every following block is the cyclic average of a nonnegative expression.
 def sos(arg,V):
  return len(V),[16*(1 if i==k else 2)*cyc(arg*V[i]*V[k]) for i,k in tri(len(V))]
 seen=set()
 def scalar(arg):
  q=16*cyc(arg);k=str(q)
  if k not in seen:
   seen.add(k);yield 1,[q]
 if sign<0:
  yield sos(1,[q*z for q,z in combinations_with_replacement([N]+s+h[:3],2)])
  for F in combinations_with_replacement(factors,4):yield from scalar(prod(F))
 else:
  yield sos(1,[q*z for q in h[:3] for z in [N]+s]+[q*z for q,z in combinations_with_replacement(h[:3],2)]+[q*z for q,z in combinations(s,2)])
 for a,b in combinations_with_replacement(factors,2):
  yield sos(a*b,h[:3]+([N]+s if sign<0 else []))
  yield from scalar(a*b*t*t)
  if sign>0:
   for i in range(1,4):yield from scalar(a*b*s[0]*s[i])
 yield sos(t*t,h[:3]+s+g+[N])
 yield from scalar(t**4)
 det=[s[i]*y[i]-t*t-g[i]**2 for i in R]
 for q in R:
  for i,k in combinations(R,2):yield from scalar(s[i]*s[k]*det[q])
  yield from scalar(t*t*det[q])
 yield sos(1,[g[i]*g[k] for i,k in combinations(R,2)]+[N*z for z in h[:3]]+[q*z for q in h[:3]for z in h[:3]+s]+[t*t])
 for i in range(1,4):
  yield from scalar(s[0]*y[0]*s[i]*y[i]-g[0]**2*g[i]**2)
  yield sos(s[0]*s[i],g)
  yield from scalar(det[0]*g[i]**2)
  for a in factors:yield from scalar(s[0]*a*det[i])
 for i,k in combinations(range(1,4),2):
  for a in factors:yield sos(s[0]*a,[g[i],g[k]])
 yield 0,[-64*substitute(target)]
def verify(sign,H):
 data=json.loads(Path(__file__).with_name('high.json' if sign>0 else 'low.json').read_text())
 v=[q*data['den'] for q in data['base']]
 for i,q in data['fix']:v[i]+=q
 den=v.pop()
 assert den>0 and all(type(x)==int for x in v+[den])
 I=list(inp(sign))
 assert [d for d,b in H[:-1]]==[d for d,b in I[:len(H)-1]]
 for tag,X in [('input',I),('hit',H)]:
  total=den*X[-1][1][0];k=0
  for d,terms in X[:-1]:
   assert d>0 and len(terms)==d*(d+1)//2
   A=fmpz_mat(d,d)
   for (i,l),q in zip(tri(d),terms):
    A[i,l]=A[l,i]=v[k]
    total+=q*v[k];k+=1
   if tag=='input':
    # All eigenvalues are real. det(tI+A) has positive coefficients.
    assert all(x>0 for x in (-A).charpoly().coeffs()),(k,d)
  if tag=='input':assert k==len(v)
  assert not total,(tag,len(total.to_dict()),list(total.terms())[:3])
  print(sign,tag,k,'OK')
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Run without -O')
 H=list(hit())
 for sign in [1,-1]:verify(sign,H)
