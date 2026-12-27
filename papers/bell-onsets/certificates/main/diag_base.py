"""Linear polynomial identities for the diagonal-label contact."""
from pathlib import Path
from functools import lru_cache
from itertools import product
from math import comb
import heapq,sys
import cholesky as ch
from cholesky import m,t,x,y,u,v,w,z,gam,ctx,one,zero
from flint import fmpz_poly,fmpz_mat,arb,arb_mat,arb_poly,ctx as precision
import numpy as np
here=Path(__file__).resolve().parent
other=here.parent/'label'
sys.path.insert(0,str(other))
from diagonal import blocks
precision.prec=240
@lru_cache(None)
def root():
 return [arb(a,'1.001e-48')for a in (other/'contact.txt').read_text().split()]
def rays(r):
 return [-b/a for a,b,d in blocks(*r[:9])]
def labels(r):
 return [entry for q,s in zip(r[9:],rays(r))for entry in (q*s*s,q*s,q)]
def assign(p):return p.subs({'w':0})
def groups():
 for a,b in product(range(2),repeat=2):
  for g in ch.cbases(a,b):
   S=[assign(f)for f in g]
   keys=sorted(set(k[1:]for f in S for k in f.to_dict()))
   cols=[];M=[]
   for f in S:
    vals=f.subs({'m':2}).to_dict()
    row=[vals.get((0,)+k,0)for k in keys]
    if row and fmpz_mat(M+[row]).rank()>len(M):cols.append(f);M.append(row)
   yield cols
def targets():
 it=iter(ch.ctargets());out={}
 for ix in ch.idx:
  for i,j in enumerate(ix):
   for k in ix[:i+1]:
    P=next(it)
    if j//2==k//2:out[j,k]=assign(P)
 assert len(out)==12
 return [out[k]for k in sorted(out)]
@lru_cache(None)
def raw():
 base=list(groups())
 def sq(g,wt):return [wt*a*b*(1 if i==j else 2) for i,a in enumerate(g)for j,b in enumerate(g[:i+1])]
 C=[x for i,g in enumerate(base) for x in sq(g,gam**(i//8))]
 q=len(C)
 C.extend([-p for p in targets()])
 for d in range(3):
  for g in base[8:]:C.extend(sq(g,t**d))
 u=(len(C)-q-12)//3
 rows={}
 for j,f0 in enumerate(C):
  for k,a in f0.to_dict().items():
   assert not ch.parity(k)
   r=rows.setdefault(k[1:],{})
   if j not in r:r[j]=fmpz_poly()
   r[j][k[0]]=a
 assert len(rows)==1269
 assert q+12+3*u==2049
 return base,rows,q,u

def make(c):
 _,r,q,u=raw()
 return [d.copy()for d in r.values()],q+12+3*u
def setups(c):
 base,r,q,u=raw()
 return [len(g)for g in base],q,u
un=fmpz_poly([1])
def peval(P,m):
 v=0
 for c in reversed(P.coeffs()):v=v*m+int(c)
 return v
def check(p):
 assert not arb_poly(list(p))(root()[0]).contains(0)

def slim(r):
 g=None
 for a in r.values():
  g=a if g is None else g.gcd(a)
  if g==1:return r
 if r:check(g)
 return {j:a//g for j,a in r.items()} if r else {}
def plan(c=1):

 n,q,u=setups(c)
 rows,num=make(c)
 print("setup",c,n,q,u,len(rows),num,flush=True)
 rows=[slim(r)for r in rows]
 ids=[set()for _ in range(num)];heap=[];hi=[]
 def up(i,r):
  for j in r:ids[j].add(i)
  if any(j<q for j in r):heapq.heappush(heap,(len(r),i))
  elif r:hi.append(i)
 for i,r in enumerate(rows):up(i,r)
 piv=[]
 while heap:
  selected=[]
  for _ in range(14):
   while heap:
    n0,i=heapq.heappop(heap)
    if n0==len(rows[i]):selected.append((n0,i));break
  if not selected:break
  _,_,j,i=min((n0*(len(ids[j])+2)*(1+int(a.degree()>0 and len([z for z in a if z])>1)*8),a.degree(),j,i)for n0,i in selected for j,a in rows[i].items() if j<q)
  for n0,l in selected:
   if i!=l:heapq.heappush(heap,(n0,l))
  h=rows[i];rows[i]={};p=h[j];check(p);piv.append((j,h))
  for l in h:ids[l].remove(i)
  for k in list(ids[j]):
   r=rows[k]
   for l in r:ids[l].remove(k)
   v=r.pop(j);g=p.gcd(v);check(g);v=v//g;w=p//g
   if w!=1:r={l:x*w for l,x in r.items()}
   for l,a in h.items():
    if l==j:continue
    r[l]=r.get(l,0)-v*a
    if not r[l]:del r[l]
   if r:
    rows[k]=slim(r);up(k,rows[k])
   else:rows[k]={}
  if len(piv)%250==0:print('step',len(piv),sum(map(len,rows)),p.degree(),flush=True)
 print("pivots",len(piv),sum(len(r) for j,r in piv),len(hi),'remaining',len([r for r in rows if r]),flush=True)
 for r in rows:
  if not r:continue
  assert all(q<=k<q+12 for k in r)
 active=[r for r in rows if r]
 while active:
  h=min(active,key=len);j=min(h,key=lambda j:(len(list(x for x in h[j] if x)),h[j].degree(),j))
  check(h[j]);piv.append((j,h));active.remove(h);print("H pivot",j-q,h[j])
  for i,r in enumerate(active):
   if j not in r:continue
   v=r[j]
   active[i]=slim({k:p for k in set(h)|set(r)if (p:=h[j]*r.get(k,0)-v*h.get(k,0))})
  active=[r for r in active if r]
 assert len(piv)==550
 return piv
def lcm(a,b):return a*(b//a.gcd(b))
def kernel(c,piv=None):
 if piv is None:piv=plan(c)
 n,q,u=setups(c);size=q+12+3*u
 free=sorted(set(range(size))-set(j for j,r in piv))
 K={j:({j:un},un)for j in free}
 for j,r in piv[::-1]:
  den=un
  for k in r:
   if k!=j:den=lcm(den,K[k][1])
  row={}
  for k,p in r.items():
   if k==j:continue
   f=-(den//K[k][1])*p
   for l,b in K[k][0].items():row[l]=row.get(l,0)+f*b
  row={l:b for l,b in row.items()if b}
  den*=r[j];g=den
  for b in row.values():
   g=g.gcd(b)
   if g==1:break
  K[j]=({l:b//g for l,b in row.items()},den//g)
 den=un
 for k,r in K.values():den=lcm(den,r)
 if den(2)<0:den=-den
 basis=[{l:(den//K[k][1])*p for l,p in K[k][0].items()}for k in range(size)]
 print('den',den,'co',sum(map(len,basis)),'degree',max(p.degree() for row in basis for p in row.values()),flush=True)
 return basis,den,free
def verify(c,raw):
 rows,num=make(c);basis,den,free=raw
 assert len(basis)==num
 for r in rows:
  a={}
  for j,v in r.items():
   for k,p in basis[j].items():a[k]=a.get(k,0)+v*p
  assert not any(a.values())
 for i in free:assert basis[i]=={i:den}
 assert len(free)==1499
 print('verified',c,len(rows))
