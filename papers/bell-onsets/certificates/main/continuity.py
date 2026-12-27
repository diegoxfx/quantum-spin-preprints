"""Finite certificate from the algebraic endpoint to m=10343/5000.

The script verifies the rational projector identities from scratch. It uses the
endpoint enclosures, which must first be justified by enclose.verify(). All
small indices are zero-based. Only the seed files are chosen numerically.
"""
from flint import arb as R, arb_poly as P, arb_mat, fmpz_mat, fmpz_poly
from functools import lru_cache
from pathlib import Path
from math import comb
from time import perf_counter
import sys
import enclose as end, transport as tr
root=Path(__file__).resolve().parent
assert __debug__
rho=24
def seed(name):
 lines=(root/('bridge'+name+'.txt')).read_text().splitlines()
 return [P([R(int(c))/10**18 for c in row.split()])for row in lines]
def center(p):
 return p.subs({'t':0,'x':0,'y':0,'u':1,'v':0,'w':0,'z0':1,'z1':0,'z2':0,'z3':0,'z4':0})
def center_maps(m0):
 # Express the uncentered list minus its flat evaluation times a unit pivot.
 result=[]
 for j,(G,H)in enumerate(zip(tr.groups(1),tr.groups(0))):
  if G==H:
   assert all(not center(p)for p in H)
   result.append(None);continue
  flat=(tr.gam if j<8 else 1-tr.t)*tr.z[0]*(tr.ch.u if j%8>=4 else tr.ch.u**2)
  assert center(flat)==1
  Z=[p-center(p)*flat for p in H]
  X=G+([tr.m*p for p in G]if j==0 else [])
  pol=[p.to_dict()for p in X+Z]
  keys=sorted(set(k for p in pol for k in p))
  V=fmpz_mat([[p.get(k,0)for p in pol[:len(X)]]for k in keys])
  W=fmpz_mat([[p.get(k,0)for p in pol[len(X):]]for k in keys])
  U=(V.transpose()*V).solve(V.transpose()*W)
  assert V*U==W
  result.append(arb_mat([[R(U[k,l])+(m0*R(U[k+len(G),l])if j==0 else 0)for l in range(len(H))]for k in range(len(G))]))
 return result+result[8:]
def tri(A):
 return [A[i,j]for i in range(A.nrows())for j in range(i+1)]
def ray0(s):
 a=s[10:13]+[R(1)]
 b=s[15:17]+s[13:15]
 H=[tri(arb_mat([[x*y for x in v]for y in v]))for v in (a,b)]
 # Orthogonal projection on I,Z,Y in the first factor.
 for j in (3,4,6,7):
  H[0][j]=(H[0][j]-H[1][j])/2;H[1][j]=-H[0][j]
 return [x*rho/25 for k in H for x in k]
def reverse(H):
 # Within each 4-dimensional sector reverse all four indices.
 return [H[b+(3-j)*(4-j)//2+3-i]for b in (0,10)for i in range(4)for j in range(i+1)]
def controls(x,d):
 return [sum(u*x[k]for k,u in enumerate(row))for row in weights(d)]
@lru_cache(None)
def weights(d):
 return [[R(comb(j,k))/comb(d,k) for k in range(j+1)] for j in range(d+1)]
def positive(V,sizes):
 k=0;cnt=0;d=max(z.degree()for z in V)
 assert d>=0
 for n in sizes:
  z=V[k:k+n*(n+1)//2];k+=len(z)
  # Compute the Bernstein coefficients of all entries simultaneously.
  A=arb_mat([[R(comb(i,j))/comb(d,j) if j<=i else R(0) for j in range(d+1)]for i in range(d+1)])
  B=arb_mat([[p[j]for p in z]for j in range(d+1)])
  for row in (A*B).tolist():
   v=[[row[max(i,j)*(max(i,j)+1)//2+min(i,j)]for j in range(n)]for i in range(n)]
   # LDL^T elimination without square roots.
   for i in range(n):
    q=v[i][i]
    assert q>0,(cnt,n,i,q)
    for j in range(i+1,n):
     mul=v[j][i]/q
     for l in range(i+1,j+1):v[j][l]-=mul*v[l][i]
   cnt+=1
 assert k==len(V)
 return cnt
def root_polynomial(m0):
 return P([m0,R(10343)/5000-m0])
@lru_cache(None)
def projector(c):
 raw=tr.kernel(c)
 tr.verify(c,raw)
 K,D,free=raw
 assert D==(fmpz_poly([0]*7+[-128,0,128])if c else fmpz_poly([0,0,0,32]))
 n,q,u=tr.setups(c)
 assert len(K)==q+20+3*u
 assert (all(k>=q and k<q+20 for i in range(q,q+20)for k in K[i]))
 assert all(j in free for j in range(q+20,len(K)))
 if not c:assert all(j in free for j in range(q,q+20))
 return K,D,free,n,q,u
@lru_cache(None)
def polynomial_map(c,flip):
 K,D,free,n,q,u=projector(c)
 m0=end.refine()[0]
 M=root_polynomial(m0)
 top=max(v.degree()for row in K for v in row.values())
 @lru_cache(None)
 def convert(co):
  if flip:co=(co+(0,)*(top+1-len(co)))[::-1]
  return P(list(co))(M)
 def cal(p):return convert(tuple(map(int,p)))
 d=cal(D)
 assert all(v>0 for v in controls(d,d.degree()))
 return [{j:cal(z)for j,z in row.items()}for row in K[:q+20]],d
def dot(row,X):
 return sum((p*X[k] for k,p in row.items()),P([]))
def divided(p):
 # Vanishing follows algebraically from the projector at the endpoint.
 # The interval check detects inconsistencies, not exact equality.
 assert p[0].contains(0),p[0]
 return p.right_shift(1)
def label(s):
 v=ray0(s);w=seed('H');assert len(v)==len(w)==20
 K,d=polynomial_map(1,False)
 rows=[{j-len(K)+20:p for j,p in row.items()}for row in K[-20:]]
 H=[P([1,-1])*divided(dot(row,v)-d*r)+dot(row,w)for row,r in zip(rows,v)]
 n=positive(H,[4,4]);print("label",n,flush=True)
 return H,d,v,n
def band(i,L,centermaps):
 mode,flip,name=end.BANDS[i]
 c=int(mode=='flat')
 A,B=end.interval(name);a=R(A)/100000;b=R(B)/100000
 assert -1<=a<b<=1 and c==int(A<=0<=B)
 K,D,free,sizes,q,u=projector(c)
 W,d=polynomial_map(c,flip)
 H,dh,v,_=L
 if flip:H=reverse(H);v=reverse(v)
 X=end.enclosures(name)
 if c:X=[z if b0 is None else b0*z*b0.transpose()for b0,z in zip(centermaps,X)]
 sizes=sizes+sizes[8:]
 assert [p.nrows()for p in X]==sizes
 x=[e*rho/25 for p in X for e in tri(p)]
 assert len(x)==q+u
 y=[P([])for _ in x]
 ind=[j for j in free if j<q]+list(range(q,q+u))
 seeds=seed('%02d'%i)
 assert len(ind)==len(seeds)
 for j,t in zip(ind,seeds):y[j]=t
 def combine(g,h):
  return g[:q]+h+[-a*b*r for r in g[q:]]+[(a+b)*r for r in g[q:]]+[-r for r in g[q:]]
 X0=combine(x,v);Y=combine([g*dh for g in y],H)
 # ordinary and weighted blocks of the numerator of the strict correction
 e=P([1,-1])*dh
 Z=[e*divided(dot(row,X0)-d*z)+dot(row,Y)for row,z in zip(W[:q],x[:q])]
 Z.extend(d*dh*y[j]for j in range(q,q+u))
 n=positive(Z,sizes)
 print('band',i,name,n,flush=True)
 return n
def verify(indices=None):
 start=perf_counter();s=end.refine();assert R("2.068981069769222","1e-15").contains(s[0])
 maps=center_maps(s[0])
 L=label(s);cnt=L[-1]
 if indices is None:indices=range(len(end.BANDS))
 for i in indices:
  cnt+=band(i,L,maps)
  print('elapsed',round(perf_counter()-start,2),flush=True)
 print('verified',len(indices),'bands,',cnt,'positive controls',flush=True)
if __name__=='__main__':verify([int(i)for i in sys.argv[1:]] or None)
