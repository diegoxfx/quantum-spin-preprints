from flint import fmpz_mpoly_ctx,fmpz_poly,fmpz_mat
from itertools import product,combinations_with_replacement as cwr
ctx=fmpz_mpoly_ctx.get(('m','t','x','y','u','v','w','i','z0','z1','z2','z3','z4'))
m,t,x,y,u,v,w,i,*z=ctx.gens()
one=ctx.constant(1);zero=ctx.constant(0)
def mod(a):return a%(i*i+1)
def re(a):return mod(a).subs({'i':0})
def bar(a):return 2*re(a)-a
h,r,f,g=[m,1],[m,-1],[1,-m],[-1,-m]
L=[[1+t,x+i*y],[x-i*y,1-t]]
R=[[1+u,v+i*w],[v-i*w,1-u]]
gam=1-t*t-x*x-y*y
eta=1-u*u-v*v-w*w
b=z[1]+z[2]+i*(z[3]+z[4])
e=-z[1]+z[2]+i*(-z[3]+z[4])
def mv(A,B):return [mod(sum(p*q for p,q in zip(row,B)))for row in A]
def col(s,j):
 a=[int(j==0),int(j==1)];d=[s*a[0],-s*a[1]]
 aa,dd,hh,rr=[mv(L,B)for B in (a,d,h,r)]
 return [mod(2*z[0]*(aa[k]*rr[l]*f[o]+hh[k]*dd[l]*g[o])+b*(aa[k]*rr[l]+rr[k]*dd[l])*h[o]+e*(aa[k]*hh[l]+hh[k]*dd[l])*r[o]) for k,l,o in product(range(2),repeat=3)]
idx=[[0,1,6,7],[4,5,2,3]]
def parity(k):
 return ((k[2]+k[3]+k[5]+k[6]+k[10]+k[12])%2)+2*((k[3]+k[6]+k[11]+k[12])%2)

N=[[one,v+i*w],[v-i*w,u*u+v*v+w*w]]
def cgroups(a,d):
 S=[one]if a else[one,t,x,y]

 piv=(gam if not a else 1-t)*z[0]
 # choose an explicit pivot for odd flat condition; even one uses D^2
 def center(o):
  q=mod(o)
  return q-q.subs({'t':0,'x':0,'y':0,'u':1,'v':0,'w':0,'z0':1,'z1':0,'z2':0,'z3':0,'z4':0})*piv*(u if d else u*u)
 if not a:
  for o in ([u,u*v,u*w] if d else [one,u*u,v,w,v*v,v*w,w*w]):
   yield center(o*gam*z[0])
  for shear,sign in [(b,1),(e,-1)]:
   for o in ([u,u*v,u*w]if d else[u*u,v+sign*m,w,v*v-m*m,v*w,w*w]):
    yield center(o*shear*gam)
 for s in S:
  # G rank one, B-axis N=e1
  for l in ([u*v,u*w] if d else [u*u]):
   for j in range(2):
    yield center(s*l*((b-2*m*z[0])*mv(L,r)[j]-e*mv(L,h)[j]))
    yield center(s*l*z[0]*L[j][1])
    yield center(s*l*z[0]*L[1][j])
  if d:
   for j in range(2):
    for k in range(2):yield center(s*u*L[j][k]*z[0])
    for l in [mv(L,r)[j],bar(mv(L,r)[j])]:yield center(s*u*l*b)
    for l in [mv(L,h)[j],bar(mv(L,h)[j])]:yield center(s*u*l*e)
  else:
   for l in [one,v,w]:
    for j in range(2):
     yield center(s*l*(mv(L,r)[j]*(2*z[0]*(1-m*(v+i*w))+b*(m+v+i*w))+e*mv(L,h)[j]*(m-v-i*w)))
     yield center(s*l*z[0]*(L[j][0]+L[j][1]*(v+i*w)))
def cbases(a,d):
 G=[{}for _ in range(4)]
 for o in cgroups(a,d):
  for f0 in [re(o),re(i*o)]:
   for j in range(4):
    h0=ctx.from_dict({k:v for k,v in f0.to_dict().items()if parity(k)==j})
    if h0:G[j][str(h0)]=h0
 for H in G:
  keys=set(k[1:]for f0 in H.values()for k in f0.to_dict())
  def vals(y):
   d={}
   for k,v in y.to_dict().items():d[k[1:]]=d.get(k[1:],0)+int(v)*2**k[0]
   return [d.get(k,0)for k in sorted(keys)]
  T=[];cols=[]
  for y0 in sorted(H.values(),key=lambda r:len(r.to_dict())):
   row=vals(y0)
   if fmpz_mat(T+[row]).rank()>len(T):
    T.append(row);cols.append(y0)
  yield cols
def ctargets():
 S=[col(s,j)for s in [1,-1]for j in range(2)]
 for block in idx:
  for a in range(4):
   for d in range(a+1):
    j,k=block[a],block[d]
    F=N[j//4][k//4]*sum(bar(S[j%4][2*l+p])*N[p][q]*S[k%4][2*l+q]for l,p,q in product(range(4),range(2),range(2)))
    F=re(F)*(1 if j==k else 2)
    c=F.subs({'t':0,'x':0,'y':0,'u':1,'v':0,'w':0,'z1':0,'z2':0,'z3':0,'z4':0})
    yield F-c*gam**2*u**2
def callcols():
 for a,d in product(range(2),repeat=2):
  for g0 in cbases(a,d):
   yield [gam**a*y0*x0*(1 if l==k else 2) for l,y0 in enumerate(g0)for k,x0 in enumerate(g0[:l+1])]
 targets0=list(ctargets())
 for j in [0,10]:yield [-p for p in targets0[j:j+10]]
def craw():
 cols=list(callcols());rows={}
 for j,f0 in enumerate(y for grp in cols for y in grp):
  for k,v0 in f0.to_dict().items():
   assert not parity(k)
   row=rows.setdefault(k[1:],{})
   if j not in row:row[j]=fmpz_poly()
   row[j][k[0]]=v0
 return list(rows.values())

from math import comb,factorial
from pathlib import Path
dims=[33,29,27,29,25,24,22,24,7,8,6,8,8,7,7,7,4,4]
def verify(path,rows):
 with open(path)as file:
  a,b,d=map(int,next(file).split())
  y0=[fmpz_poly(list(map(int,row.split())))for row in file]
 assert len(y0)==3248 and d==1000000 and a<b
 for row in rows:
  assert not sum(p*y0[j]for j,p in row.items())
 n=max(v0.degree()for v0 in y0)
 def entry(i,k):
  return factorial(i)*factorial(n-i)*d**(n-k)*sum(comb(k,j)*comb(n-k,i-j)*a**(k-j)*b**j for j in range(max(i+k-n,0),min(i,k)+1))
 controls=fmpz_mat([[entry(i,k)for k in range(n+1)]for i in range(n+1)])*fmpz_mat([[o[k]for o in y0]for k in range(n+1)])
 for i in range(n+1):
  off=0
  for l in dims:
   B=fmpz_mat([[controls[i,off+max(j,k)*(max(j,k)+1)//2+min(j,k)]for j in range(l)]for k in range(l)])
   p=B.charpoly()
   assert all(p[l-j]*(-1)**j>0 for j in range(l+1)),(a,i,l,off)
   off+=l*(l+1)//2
  assert off==3248
 print(a,b,d,n,"ok",flush=True)
 return a,b
if __name__=='__main__':
 assert __debug__
 assert [len(B)for a,d in product(range(2),repeat=2)for B in cbases(a,d)]+[4,4]==dims
 G=sum(list(cbases(0,0)),[])
 W=sum(list(cbases(1,1)),[])
 assert all(p in G for p in [gam*(1-u*u)*z[0],gam*v*z[0],gam*w*z[0]])
 assert all(p in W for p in [2*t*u*z[0],x*u*z[0],-y*u*z[0]])
 for j in range(1,5):
  assert any(p.subs({'t':0,'x':0,'y':0})in [m*u*z[j],-m*u*z[j]] for p in W)
 rows=craw()
 left=2000000
 for name in [Path(__file__).with_name('ch2000000.txt')]:
  a,b=verify(name,rows)
  assert a==left
  left=b
 assert left==2068600
