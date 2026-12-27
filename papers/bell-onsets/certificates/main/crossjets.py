"""Minors for the derivative conditions at the crossings of two null families."""
from jets import *
from itertools import combinations_with_replacement
from flint import acb
from math import factorial
R=arb
I=acb(0,1)
def chart(s,r,bs,es,base,ds=0,dr=0,db=0,de=0,dc=0):
 den=1+s*s
 dir=1 if isinstance(ds,acb)or isinstance(dr,acb)or isinstance(db,acb)or isinstance(de,acb)else 0
 if dir:
  ds,dr,db,de=map(acb,(ds,dr,db,de))
  tx=-4*s*ds.imag/(den*den);xx=2*ds.real/den;xy=2*(1-s*s)*ds.imag/(den*den)
  v,w=dr.real,dr.imag;bs,es=db,de;base=dc
 else:
  tx=(1-s*s)/den;xx=R(0);xy=2*s/den
  v,w=R(0),r
 return [tx,xx,xy,R(0),v,w,R(base),(bs-es).real/2,(bs+es).real/2,(bs-es).imag/2,(bs+es).imag/2]
def geom(m,ray1,ray2,kind):
 a,b,c,d=ray1;g,h,e,f=ray2
 if kind=='last':
  s=(-a*g/(d*f)).sqrt();r=-s*f/g
 else:
  T=(a-d)*(e-h)+b*g+c*f
  D=(T*T-4*b*f*c*g).sqrt()
  s=((-T+(D if kind=='cross1' else -D))/(2*b*f)).sqrt();r=1/s
 u=I*s;v=I*r
 print('chart',kind,((1-s*s)/(1+s*s)).str(10),flush=True)
 F=(m-u)*(1-m*v);G=-(m+u)*(1+m*v)
 A=a+b*u+c*v+d*u*v;B=a-b*u-c*v+d*u*v
 K=(m-u)*(m+v);J=(m+u)*(m-v)
 def point(bs,s0):
  es=(-2*F*s0-K*bs)/J
  p=chart(s,r,bs,es,s0)
  def delta(du,dv,db=0,dc=0):
   dK=-du*(m+v)+(m-u)*dv;dJ=du*(m-v)-(m+u)*dv
   dF=-du*(1-m*v)-(m-u)*m*dv
   dG=-du*(1+m*v)-(m+u)*m*dv
   dS=-2*F*dc if not s0 else -2*s0*(A*dF+B*dG)/(A+B)-2*F*dc
   de=(dS-K*db-dK*bs-dJ*es)/J
   return chart(s,r,bs,es,s0,acb(du),acb(dv),acb(db),de,dc)
  return p,delta
 if kind!='last':
  for bs in (acb(0),acb(1),I):
   p,delta=point(bs,1)
   for du,dv in [(1,0),(0,1)]:
    d=delta(du,dv)
    for j in range(11):
     yield p,[(z,(i,j))for i,z in enumerate(d)if not z.is_zero()]
   normals=[delta(1,0),delta(I,0),delta(0,1),delta(0,I)]
   for Di,Dj,Dk in combinations_with_replacement(normals,3):
    yield p,[(wi*wj*wk,(i,j,k)) for i,wi in enumerate(Di) if not wi.is_zero() for j,wj in enumerate(Dj) if not wj.is_zero() for k,wk in enumerate(Dk) if not wk.is_zero()]
  V=2*m*(A*(m-u)+B*(m+u))/(A+B)
  bs=(-2*F+(m-v)*V)/(2*m*(m-u))
  pairs=[(bs,1)]
 else:pairs=[(acb(1),0),(I,0),(1+I,0)]
 for bs,s0 in pairs:
  p,delta=point(bs,s0)
  yield p,[(R(1),(3,3))]
  ds=[delta(1,0),delta(I,0),delta(0,1),delta(0,I),delta(0,0,1),delta(0,0,I)]
  if kind=='last':ds.extend([chart(s,r,bs,acb(0),0,acb(0),0,0,de,0)for de in (I/J,1/J)])
  for direction in ds:
   yield p,[(z,(3,3,i))for i,z in enumerate(direction)if not z.is_zero()]
 if kind=='last':
  for B in [acb(0),acb(1),I]:
   for SS in [acb(1),1+I]:
    q=(SS-B*K)/J
    yield from plain(chart(s,r,B,q,0))
def plain(x):
 yield x,[(R(1),())]
 for i in range(11):yield x,[(R(1),(i,))]
def jets(m,x,y,S,kind):
 # The 41 independent base rows are checked in jets.py.
 for pt in S:yield from plain(pt)
 yield from geom(m,x,y,kind)
def single(m,func,rs,cs):
 U=[]
 for j in cs:
  g=columns()[j]
  B={}
  for k,v in g.to_dict().items():
   assert not k[7]
   I=tuple(map(int,k[1:7]+k[8:]))
   B[I]=B.get(I,0)+int(v)*m**int(k[0])
  U.append(B)
 Y=[]
 for r in rs:
  x,fun=func[r]
  @lru_cache(None)
  def vals(e):
   z=R(0)
   for b,jj in fun:
    p=list(e);u=1
    for j in jj:u*=p[j];p[j]-=1
    if not u:continue
    h=b*u
    for k,n in enumerate(p):
     if n:h*=x[k]**n
    z+=h
   return z
  Y.append([sum(v*vals(e)for e,v in b.items())for b in U])
 V=arb_mat(Y).det()
 assert not V.contains(0)
 print('verified',len(rs),V.str(8),flush=True)
def generate(root):
 import ast
 path=here/'cross_indices.txt'
 records= ast.literal_eval(path.read_text())
 for rev,which,count in [(False,'cross1',51),(False,'cross2',51),(True,'cross1',51),(True,'cross2',51),(True,'last',58)]:
  m,x,y,P,flat,atom=pts(root,rev)
  func=list(jets(m,x,y,P,which))
  rs,cs=records.pop(0)
  assert len(rs)==len(cs)==count
  single(m,func,rs,cs)
 assert not records
if __name__=='__main__':
 from algebra import certify
 generate(certify())
