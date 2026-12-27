from mats import *
import mats
from interval import row
from flint import fmpq_mat
import itertools
def extract(f):
 den=mats.setparam(f)
 d={}
 for m,(u,l) in enumerate([(0,0),(0,1),(0,2),(1,1),(1,2),(2,1),(2,2)]):
  for i,p in enumerate(mats.v[m]):
   for z,c in p.to_dict().items():
    for a in range(u+1):
     for b in range(l+1):
      key=(i,*z,a,b)
      d[key]=d.get(key,0)+c*comb(u,a)*comb(l,b)*den
 return {k:v for k,v in d.items() if v},den
def controls(deg=32):
 fs=[Q(i,deg) for i in range(deg+1)]
 ds,dens=zip(*[extract(f) for f in fs])
 keys=sorted(set.union(*(set(d) for d in ds)))
 M=fmpq_mat([row(f,deg) for f in fs]).inv()
 Y=M*fmpq_mat([[den]+[d.get(k,0) for k in keys] for den,d in zip(dens,ds)])
 return [{k:v/r[0] for k,v in zip(keys,r[1:]) if v} for r in Y.tolist()]
def lift(d):
 z=(0,)*5;t=(1,0,0,0,0)
 def get(i,k=z):return d.get((i,*k),0)
 a=get(1)-get(8)
 b=get(10)
 h=get(4,t)*2*get(12)/(a-b)
 assert a>b and h<0
 D={}
 extra={}
 for (i,*k),val in d.items():
  k=tuple(k)
  if i==8:
   extra[k]=val
   continue
  D[(i,*k)]=val
 extra[t]=extra.get(t,0)-h
 D[(8,*t)]=h
 for k,v in extra.items():
  for j in [1,2]:D[(j,*k)]=D.get((j,*k),0)-v
 res={}
 def add(k,i,j,v):
  if k not in res:
   res[k]=np.full((11,11),Q(0),dtype=object)
  res[k][i,j]+=v
  if i!=j:res[k][j,i]+=v
 pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
 for (i,*k),v in D.items():
  if not v:continue
  factors=[j for j,p in enumerate(k) for _ in range(p)]
  if i==0:
   a,b=factors[:2];k[a]-=1;k[b]-=1
   add(tuple(k),a,b,v if a==b else v/2)
  elif i<=3:
   for g in [4,7]:add(tuple(k),g+i,g+i,v)
  else:
   a,b=pairs[(i-4)//2]
   if a==0:
    j=factors[0];k[j]-=1
    add(tuple(k),j,b+4 if i%2==0 else b+7,v if i%2==0 else -v)
   elif i%2==0:
    for g in [4,7]:add(tuple(k),g+a,g+b,v)
   else:
    add(tuple(k),4+a,7+b,-v);add(tuple(k),7+a,4+b,v)
 return res,extra

def precondition(M):
 A=np.array([[float(x) for x in row] for row in M.tolist()])
 B=np.rint(np.linalg.inv(np.linalg.cholesky(A))*2**16)
 L=fmpq_mat([[int(x) for x in row] for row in B])
 assert L.det()!=0
 return L
def check(d):
 R,E=lift(d)
 z=(0,)*5
 def rad(k):return Q(1,2**sum(int(n)*j for n,j in zip(k,[6,6,6,5,4])))
 assert E[z]>sum(abs(v)*rad(k) for k,v in E.items() if k!=z)
 L=precondition(fmpq_mat(R[z].tolist()))
 T=fmpq_mat(11,11)
 B={}
 for k,r in R.items():
  V=L*fmpq_mat(r.tolist())*L.transpose()*rad(k)
  if sum(k)<=1:B[k]=V
  else:T+=fmpq_mat([[abs(v) for v in row] for row in V.tolist()])
 for signs in itertools.product([-1,1],repeat=5):
  M=B[z]
  for j,b in enumerate(signs):M=M+B[tuple(int(i==j) for i in range(5))]*b
  for j in range(11):M[j,j]-=sum(T[j,k] for k in range(11))
  H=precondition(M)
  for j,row in enumerate((H*M*H.transpose()).tolist()):
   assert 2*row[j]>sum(map(abs,row))
def weights():
 fs=[Q(i,10) for i in range(11)]
 values=[]
 for f in fs:
  mats.setparam(f)
  q=Q(1,3)+3*f/20
  values.append([(1+q*q)**4*(1-mats.p**2-mats.zeta**2)])
 B=fmpq_mat([row(f,10) for f in fs]).inv()*fmpq_mat(values)
 assert min(B.entries())>0
 print("weights",float(min(B.entries())))
if __name__=="__main__":
 weights()
 for i,d in enumerate(controls()):
  check(d)
  print("center",i,flush=True)
