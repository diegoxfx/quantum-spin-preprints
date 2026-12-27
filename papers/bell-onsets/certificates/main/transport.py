"""Projection by rational polynomial elimination. This script finds bases,
not part of the assumptions on the witness. All identities must be rechecked.
"""
import cholesky as ch,uncenter as unc
from cholesky import product,gam,t,z,m,ctx,fmpz_poly
from functools import lru_cache
from flint import arb,arb_poly
@lru_cache(None)
def regular(coeff):
 if len(coeff)==1:assert coeff[0];return
 x0=arb("2.068981069769222","1e-15")
 p=arb_poly(list(coeff))
 for z in (x0,1/x0):
  assert not p(z).contains(0), coeff
def check(p):regular(tuple(map(int,p)))
from pathlib import Path
from time import perf_counter
from math import comb
import heapq,sys,os,ast
here=Path(__file__).resolve().parent
un=fmpz_poly([1])
@lru_cache(None)
def groups(c):
 cb=(ch if c else unc).cbases
 return [V for a,d in product(range(2),repeat=2) for V in cb(a,d)]
def prodpts(g,wt):
 return [wt*b*a*(1 if i==j else 2) for i,b in enumerate(g)for j,a in enumerate(g[:i+1])]
def setups(c):
 bases=groups(c)
 n=[len(g)for g in bases]
 y=[k*(k+1)//2 for k in n];q=sum(y);u=sum(y[8:])
 return n,q,u
def make(c):
 bases=groups(c)
 columns=[x for i,v in enumerate(bases) for x in prodpts(v,gam**(i//8))]
 columns.extend([-w for w in ch.ctargets()])
 for d in range(3):
  for v in bases[8:]:columns.extend(prodpts(v,t**d))
 rows={}
 for j,f in enumerate(columns):
  for k,a in f.to_dict().items():
   assert not ch.parity(k)
   row=rows.setdefault(k[1:],{})
   if j not in row:row[j]=fmpz_poly()
   row[j][k[0]]=a
 return list(rows.values()),len(columns)
def slim(r):
 g=None
 for a in r.values():
  g=a if g is None else g.gcd(a)
  if g==1:return r
 if r:check(g)
 return {j:a//g for j,a in r.items()} if r else {}
def ptuple(piv):return [(j,{k:list(map(int,v))for k,v in r.items()})for j,r in piv]
def unpack(xs):return [(j,{k:fmpz_poly(v)for k,v in r.items()})for j,r in xs]
def plan(c):
 start=perf_counter()
 n,q,u=setups(c)
 rows,num=make(c)
 print("setup",c,n,q,u,len(rows),num,perf_counter()-start,flush=True)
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
  if len(piv)%250==0:print('step',len(piv),sum(map(len,rows)),p.degree(),perf_counter()-start,flush=True)
 print("pivots",len(piv),sum(len(r) for j,r in piv),len(hi),'remaining',len([r for r in rows if r]),perf_counter()-start,flush=True)
 for r in rows:
  if not r:continue
  assert all(q<=k<q+20 for k in r)
 active=[r for r in rows if r]
 while active:
  h=min(active,key=len);j=min(h,key=lambda j:(len(list(x for x in h[j] if x)),h[j].degree(),j))
  check(h[j]);piv.append((j,h));active.remove(h);print("H pivot",j-q,h[j])
  for i,r in enumerate(active):
   if j not in r:continue
   v=r[j]
   active[i]=slim({k:p for k in set(h)|set(r)if (p:=h[j]*r.get(k,0)-v*h.get(k,0))})
  active=[r for r in active if r]
 assert len(piv)==(1050 if c else 1051)
 return piv
def lcm(a,b):return a*(b//a.gcd(b))
def kernel(c,piv=None):
 if piv is None:piv=plan(c)
 n,q,u=setups(c);size=q+20+3*u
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
 assert len(free)==(2921 if c else 3048)
 print('verified',c,len(rows))
if __name__=='__main__':
 for c in ([int(sys.argv[1])] if len(sys.argv)>1 else [1,0]):
  piv=plan(c)
  verify(c,kernel(c,piv))
