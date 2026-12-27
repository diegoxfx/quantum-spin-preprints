from restricted import *
from uncenter import col,N,idx,bar,re,gam,u,z
from flint import fmpz
from pathlib import Path
from types import SimpleNamespace
from math import comb
import scipy.sparse as sp
import time
def target(m,a1,a2):
 S=[col(s,j)for s in [1,-1]for j in range(2)]
 D={}
 for block,c in zip(idx,[a1,a2]):
  for a in range(4):
   for d in range(a+1):
    j,k=block[a],block[d]
    P=N[j//4][k//4];P=P if j//4==k//4 else P.subs({'v':0})
    F=P*sum(bar(S[j%4][2*l+p])*N[p][q]*S[k%4][2*l+q]for l,p,q in product(range(4),range(2),range(2)))
    F=re(F)*(1 if j==k else 2)
    C=F.subs({'t':0,'x':0,'y':0,'u':1,'v':0,'w':0,'z1':0,'z2':0,'z3':0,'z4':0})
    for e,v0 in evaluate(F-C*gam**2*u**2,m).items():
     D[e]=D.get(e,0)+c[a]*c[d]*v0
 return D
def off(n):return n*(n+1)//2
def code(e):
 assert len(e)==11 and all(0<=k<=4 for k in e)
 return sum(k*5**j for j,k in enumerate(e))
V=10**68
def integer(x):
 y=x*V
 q=int(y.mid().floor().unique_fmpz())
 assert abs(y-q)<2 and abs(x)<10**9
 return q
def mul(p,q):
 d={}
 for i,a in p.items():
  for j,b in q.items():d[i+j]=d.get(i+j,0)+a*b
 return d
def gramm(G):
 assert all(sum(k[:3])<=2 and sum(k[3:6])<=2 and sum(k[6:])==1 for g in G for k in g)
 g0=[{code(e):integer(x)for e,x in g.items()}for g in G]
 return [mul(p,{k:v*(1 if i==j else 2)for k,v in q.items()})for i,p in enumerate(g0)for j,q in enumerate(g0[:i+1])]
def mult(A,o):
 return [mul(p,o)for p in A]
def array(cols):
 d={}
 for j,p in enumerate(cols):
  for k,v in p.items():
   if v:d.setdefault(k,{})[j]=v
 return d
def rect(rows,n):
 data=[];i=[];j=[]
 for k,r in enumerate(rows):
  data.extend(r.values());i.extend([k]*len(r));j.extend(r.keys())
 return sp.csc_matrix((np.array(data,float)/float(V**2),(i,j)),shape=(len(rows),n))
def prepare(mode,rev=False):
 # Floating point only selects the minor and suggests its inverse.
 # The integer checks below are independent of the accuracy of these proposals.
 s=refine();m,a,b,samp,flat0,atom=pts(s,rev)
 base=extbase(m,a,b,samp,flat0,atom,mode,rev)
 T={code(e):integer(x)*V for e,x in target(m,a,b).items()}
 assert all(sum(k[:3])<=1 for _,H,_ in base[8:] for g in H for k in g)
 C=[gramm(H)for G,H,B in base]
 A=sum(C[:8],[])+mult(sum(C[8:16],[]),{0:1,2:-1,10:-1,50:-1});D=sum(C[16:],[])
 R0=array(A);K=list(R0)
 F=rect(list(R0.values()),len(A)).toarray()
 _,r,ix=la.qr(F.T,pivoting=True,mode='economic')
 rank=np.sum(np.abs(np.diag(r))>1e-7)
 print(mode,rev,rank,F.shape,flush=True)
 assert rank==dict(plain=1010,flat=1006,atom=1003,cross=1000,last=993)[mode]
 ix=ix[:rank];keys=[K[j]for j in ix]
 _,r,jx=la.qr(F[ix],pivoting=True,mode='economic')
 jx=jx[:rank]
 B=F[ix][:,jx];Inv=la.inv(B)
 assert len(set(jx))==len(set(keys))==rank
 return SimpleNamespace(**locals())
def arrays(q,a,b):
 A,B=a,b
 assert -100000<=A<B<=100000
 s=10**10
 S=[{k:v*s for k,v in p.items()}for p in q.A]

 S+=mult(q.D,{0:-A*B,1:(A+B)*100000,2:-s})
 R0=array(S)
 return [R0[k]for k in q.keys],[q.T.get(k,0)*s for k in q.keys]
from functools import lru_cache
@lru_cache(None)
def refine():
 from flint import ctx
 ctx.prec=280
 mid=al.certify()
 ctx.prec=520
 s=al.init()
 h=R("1e-100")
 box=[R(x,h)for x in s]
 assert all(i.contains(j)for i,j in zip(mid,box))
 J=al.diff(s).inv().mid()
 A=J*al.diff(box)
 assert all(sum(abs(v-int(i==j)) for i,v in enumerate(row))<R('0.5') for j,row in enumerate(A.tolist()))
 assert all(abs(v)<h/4 for v in (J*al.fun(s)).entries())
 return box
def verify_inv(q):
 # Certify the inverse bound by a left approximate inverse with denominator D.
 n=len(q.jx);D=10**13
 assert all(len(g)<=100 for _,G,_ in q.base for g in G)
 assert len(q.A)+len(q.D)<4000
 I=[[int(round(x*D))for x in row]for row in q.Inv]
 assert max(sum(abs(t)for t in r)for r in I)<100000*D
 X=[[(q.R0[k].get(j,0)*D)//(V**2)for j in q.jx]for k in q.keys]
 Z=fmpz_mat(I)*fmpz_mat(X)
 assert max(sum(abs(Z[i,j]-int(i==j)*D*D)for j in range(n))for i in range(n))<D*D//4
 print("inverse ok",q.mode,n,flush=True)
def verify_gram(q,a,b,x):
 # Check the selected coefficient equations and a strict spectral margin.
 T=10**45
 assert len(x)<4000 and max(abs(t) for t in x)<10**10*T
 rows,y=arrays(q,a,b)
 residue=max(abs(u*T-sum(x[j]*p for j,p in row.items()))for row,u in zip(rows,y))
 assert residue*10**38<V**2*10**10*T
 offset=0
 for _,H,_ in q.base:
  n=len(H)
  a0=fmpz_mat([[x[offset+off(max(i,j))+min(i,j)]-int(i==j)*10**29 for i in range(n)] for j in range(n)])
  p=a0.charpoly()
  assert all(p[n-j]*(-1)**j>0 for j in range(n+1)),(offset,a,b)
  offset+=off(n)
 assert offset==len(x)
 print("certified",a,b,"/ 100000",flush=True)
