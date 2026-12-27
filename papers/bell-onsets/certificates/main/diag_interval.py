"""Projection and Bernstein certificate for 2.06898 <= m <= m_d."""
import diag_contact as dc, diag_base as db
from diag_rigidity import check_span
from flint import arb as R,arb_poly as P,fmpz_poly
from functools import lru_cache
from time import perf_counter
from continuity import dot,divided,positive,controls
assert __debug__
def seed(name):
 return [P([R(int(x))/10**17 for x in row.split()])for row in (dc.here/('diag_'+name+'.txt')).read_text().splitlines()]
def verify():
 start=perf_counter()
 check_span()
 m0=db.root()[0]
 left=R(206898)/100000
 assert 2<left<m0
 K,D,free=db.kernel(1)
 db.verify(1,(K,D,free))
 assert D==fmpz_poly([0,0,0,-64,0,64])
 sizes,q,r=db.setups(1)
 assert q==1620 and r==139
 assert all(j in free for j in range(q+12,len(K)))
 assert all(q<=j<q+12 for row in K[q:q+12]for j in row)
 assert len(set(free))==1499 and all(j in free for row in K for j in row)
 M=P([m0,left-m0])
 @lru_cache(None)
 def cal(co):
  return P(list(co))(M)
 d=cal(tuple(D))
 assert all(y>0 for y in controls(d,d.degree()))
 W=[{k:cal(tuple(c)) for k,c in row.items()}for row in K[:q+12]]
 h=db.labels(db.root());b=seed('label')
 assert len(h)==len(b)==12
 e=P([1,-1])
 def component(row,x,X,V):
  return e*divided(dot(row,X)-d*x)+dot(row,V)
 hl=[{j-q:p for j,p in row.items()}for row in W[q:]]
 H=[component(row,x,h,b) for row,x in zip(hl,h)]
 total=positive(H,[2]*4)
 print('Positive common label correction',total,flush=True)
 for j in range(2):
  x=dc.enclosed(j)[0]
  v=seed('bridge'+str(j))
  assert len(x)==len(v)==q+r
  def full(a,z):
   return a[:q]+z+[y*R(t) for t in dc.pointmode(j) for y in a[q:]]
  X,V=full(x,h),full(v,b)
  Z=[component(row,c,X,V)for row,c in zip(W[:q],x)]
  Z.extend(d*z for z in v[q:])
  cnt=positive(Z,sizes+sizes[8:])
  total+=cnt
  print('Positive Gram controls, band',j,cnt,flush=True)
 print('Verified m in [2.06898,m_d],',total,'positive controls, time',round(perf_counter()-start,2))
if __name__=='__main__':verify()
