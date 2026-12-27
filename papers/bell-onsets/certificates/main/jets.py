"""Independent lower-rank certificates by jets at the algebraic points."""
from functools import lru_cache
from math import prod
from itertools import product
from pathlib import Path
from flint import arb,arb_mat
import uncenter as ub
from restricted import pts
here=Path(__file__).resolve().parent
@lru_cache(None)
def columns():
 X=[]
 for a,d in product(range(2),repeat=2):
  for group in ub.cbases(a,d):
   for k in ([0] if a==0 else [0,1,2,3]):
    w=[ub.one,ub.t,ub.t**2,ub.gam][k]
    for i,g in enumerate(group):
     for h in group[:i+1]:X.append(w*g*h)
 return X
def verify(m,X,rc,n):
 rows,cols=rc
 assert n==len(rows)==len(cols)
 G=columns()
 U=[]
 for j in cols:
  B={}
  for k,v in G[j].to_dict().items():
   assert not k[7]
   e=tuple(map(int,k[1:7]+k[8:]))
   B[e]=B.get(e,0)+int(v)*m**int(k[0])
  U.append(B)
 Y=[]
 for i in rows:
  ix,dr=divmod(i,12)
  point=X[ix]
  assert len(point)==11
  @lru_cache(None)
  def value(e):
   if dr and not e[dr-1]:return arb(0)
   z=arb(e[dr-1] if dr else 1)
   for j,a in enumerate(e):
    a-=int(dr==j+1)
    if a:z*=point[j]**a
   return z
  Y.append([sum(c*value(e)for e,c in Uj.items())for Uj in U])
 det=arb_mat(Y).det()
 assert not det.contains(0),det
 print('rank at least',n,'det',det.str(8))
def run(s):
 import ast
 records=ast.literal_eval((here/'jet_indices.txt').read_text())
 for rev in [False,True]:
  m,v,w,X,flat,atom=pts(s,rev)
  for name,ext,n in ([('reverse',[],41)]if rev else [('base',[],41),('flat',[flat],45),('atom',[atom],48)]):
   print(name,flush=True)
   verify(m,X+ext,records.pop(0),n)
 assert not records
if __name__=='__main__':
 from algebra import certify
 run(certify())
