import algebra as al,uncenter as uc
from flint import arb as R,acb,arb_mat,fmpz_mat
import numpy as np, scipy.linalg as la
from itertools import product
def pts(s,rev=False):
 # Coordinates use the same order as the rank certificate in jets.py.
 m,v,y,a,t,p,q=s[:7];a1=[*s[10:13],R(1)];a2=[*s[15:17],*s[13:15]]
 if rev:m=1/m;a1=a1[::-1];a2=a2[::-1]
 a0,b0,c0,d0=a1;g,h,e,f=a2
 assert all(not y0.contains(0)for y0 in a1+a2)
 def pt(r,k):
  A=d0*h*r*r+b0*f
  B=r*(-a0*h-d0*e+b0*g+c0*f)
  C=a0*e+c0*g*r*r
  ss=(-B+k*(B*B-4*A*C).sqrt())/(2*A)
  assert not (a0-d0*ss*r).contains(0)
  u=acb(0,ss);v=acb(0,r)
  X=a0+b0*u+c0*v+d0*u*v;Y=X.conjugate()
  b=acb(k*r+1,r*r/3-2)
  e0=(-2*(X*(m-u)*(1-m*v)+Y*(m+u)*(-1-m*v))/(X+Y)-b*(m-u)*(m+v))/((m+u)*(m-v))
  return [(1-ss*ss)/(1+ss*ss),R(0),2*ss/(1+ss*ss),R(0),R(0),r,R(1),(b-e0).real/2,(b+e0).real/2,(b-e0).imag/2,(b+e0).imag/2]
 sample=[pt(R(j)/8,k)for j in [0,1,3,5,7,9,12,17,21,29,47,-4,-13]for k in [1,-1]]
 flat=list(map(R,[0,0,0,1,0,0,1,0,0,0,0]))
 l=(1+t*t)/a
 atom=[(a-l)/(a+l+2),R(0),2*t/(a+l+2),1/v,R(0),y/v,R(1),p,R(0),R(0),q]
 return m,a1,a2,sample,flat,atom
def evaluate(o,m):
 d={}
 for k,v in o.to_dict().items():
  exp=tuple(map(int,k[1:7]+k[8:]))
  d[exp]=d.get(exp,0)+int(v)*m**int(k[0])
 return d
def ev(G,x):
 def val(e):
  q=R(1)
  for i,n in enumerate(e):
   if n:q*=x[i]**n
  return q
 vals={e:val(e)for g in G for e in g}
 return [sum(c*vals[k] for k,c in g.items()) for g in G]
pivots={}
def kernel(G,X,l,uid):
 if not l:return G,None
 A=[ev(G,x)for x in X]
 ix,jx=pivots[uid];U=[A[j]for j in ix]
 assert all(0<=j<len(X) for j in ix) and len(set(ix))==l
 if len(X)==27:assert 26 in ix
 assert len(set(jx))==len(G) and sorted(jx)==list(range(len(G))) and len(ix)==l
 js=jx[:l];ks=jx[l:]
 T=arb_mat([[o[j]for j in js]for o in U])
 assert not T.det().contains(0)
 W=T.inv()*arb_mat([[o[j]for j in ks]for o in U])
 H=[];B=np.full((len(G),len(ks)),R(0),dtype=object)
 for j,k in enumerate(ks):
  h=G[k].copy();B[k,j]=1
  for i,z in enumerate(js):
   v=W[i,j];B[z,j]=-v
   for p,t in G[z].items():h[p]=h.get(p,0)-v*t
  H.append({k:v for k,v in h.items()if not v.is_zero()})
 return H,B
def basis(m,sample,flat,atom,mode):
 for a,d in product(range(2),repeat=2):
  for j,grp in enumerate(uc.cbases(a,d)):
   G=[evaluate(o,m)for o in grp]
   X=sample[:]
   l=(5-2*a) if d==0 and j in [0,3]else 0
   if mode=='flat'and j==0:X.append(flat);l+=1
   if mode=='atom'and j in [0,3]:X.append(atom);l+=1
   H,B=kernel(G,X,l,f'{mode}_{int(m<1)}_{a}_{d}_{j}')
   yield G,H,np.array([[R(int(l==j)) for l in range(len(H))]for j in range(len(H))],dtype=object)if B is None else B

def compress(H,a,m,ray1,ray2,mode,rev):
 # A further annihilation row for a crossing or the final contact.
 g,h,e,f=ray2;A,b,c,d=ray1
 if mode=='last':
  s=(-A*g/(d*f)).sqrt();r=-s*f/g
 else:
  B=(A-d)*(e-h)+b*g+c*f
  # Both certificates use the plus root in their own charts.
  s=((-B+(B*B-4*b*f*c*g).sqrt())/(2*b*f)).sqrt()
  r=1/s
 u=acb(0,s);v=acb(0,r)
 X=A+b*u+c*v+d*u*v;Y=X.conjugate()
 def point(P,Q):
  return [(1-s*s)/(1+s*s),R(0),2*s/(1+s*s),R(0),R(0),r,R(int(mode!='last')),(P-Q).real/2,(P+Q).real/2,(P-Q).imag/2,(P+Q).imag/2]
 if mode=='last':
  if a in [1,2]:return ev(H,point(acb(0),1/((m+u)*(m-v))))
  if a//4!=1:return None
  pts=[]
  for P in [acb(1),acb(0,1)]:
   Q=-P*(m-u)*(m+v)/((m+u)*(m-v))
   x=point(P,Q);x[3]=R(1);pts.append(ev(H,x))
  return max(pts,key=lambda row:max(abs(float(t))for t in row))
 if a in [1,2]:
  Q=-2*(m-u)*(1-m*v)/((m+u)*(m-v))
  D=(2*(X*(1-m*v)+Y*(1+m*v))/(X+Y)-Q*(m-v))/((m+u)*(m-v))
  x=point(acb(0),Q)
  y=point(acb(0),D);y[6]=R(0)
  r0=ev(H,y)
  x[1]=R(1);r1=ev(H,x);x[1]=R(-1);r2=ev(H,x)
  return [p+(q-r)/(1+s*s)for p,q,r in zip(r0,r1,r2)]
 if a in [4,7]:
  S=-2*(m-u)*(1-m*v)
  V=2*m*(X*(m-u)+Y*(m+u))/(X+Y)
  P=(S+(m-v)*V)/(2*m*(m-u));Q=(S-(m+v)*V)/(2*m*(m+u))
  x=point(P,Q);x[3]=R(1)
  return ev(H,x)
def extbase(m,a,b,samp,flat,atom,mode,rev):
 base=list(basis(m,samp,flat,atom,mode))
 full=base+base[8:]
 if mode not in ['last','cross']:return full
 for j in range(24):
  if 8<=j<16 and not(mode=='last' and j in [9,10]):continue
  G,H,B=full[j]
  r=compress(H,j%8,m,a,b,mode,rev)
  if r is None:continue
  uid=f'compress_{mode}_{int(rev)}_{j}'
  piv=pivots[uid]
  assert abs(r[piv])>R('1e-15')
  t=[];U=np.array([[R(int(l==j))for l in range(len(H))] for j in range(len(H))],dtype=object)
  for l,q in enumerate(H):
   if l==piv:continue
   h=q.copy();w=r[l]/r[piv];U[piv,l]=-w
   for k,p in H[piv].items():h[k]=h.get(k,0)-w*p
   t.append(h)
  full[j]=G,t,B@np.delete(U,piv,axis=1)
 return full
