"""Exact polynomial construction and rational verification for the unrestricted test."""
from flint import fmpz_mpoly_ctx
from itertools import product,combinations_with_replacement
from math import comb,factorial
ctx=fmpz_mpoly_ctx.get(('m','t','x','y','i','z0','z1','z2','z3','z4'))
m,t,x,y,i,*z=ctx.gens()
n=m*m+1
N=n*n
gam=1-t*t-x*x-y*y
def re(a):return (a%(i*i+1)).subs({'i':0})
def bar(a):return 2*re(a)-a
def mod(a):return a%(i*i+1)
h,g1,f,g=[m,1],[m,-1],[1,-m],[-1,-m]
U=[[1+t,x+i*y],[x-i*y,1-t]]
def transform(A):return [sum(x*y for x,y in zip(row,A)) for row in U]
def k(*A):return [x*y*d for x,y,d in product(*A)]
def rays(sig,j):
 A=[int(j==0),int(j==1)]
 B=[sig*A[0],-sig*A[1]]
 a,b,r,s=map(transform,[A,B,h,g1])
 R=[u+v for u,v in zip(k(A,g1,f),k(h,B,g))]
 X=[u+v for u,v in zip(k(a,s,f),k(r,b,g))]
 Y=[u+v for u,v in zip(k(a,s,h),k(s,b,h))]
 Z=[u+v for u,v in zip(k(a,r,g1),k(r,b,g1))]
 beta=z[1]+z[2]+i*(z[3]+z[4])
 eps=-z[1]+z[2]+i*(-z[3]+z[4])
 return R,[mod(2*z[0]*u+beta*v+eps*w)for u,v,w in zip(X,Y,Z)]
def basis():
 for d in (2,1):
  for r in range(4):
   g=[]
   for p in combinations_with_replacement(range(4),d):
    l,a,b=[p.count(j)for j in [1,2,3]]
    if l+a+b==0:continue
    for j,sign in enumerate([0,0,1,3,2]):
     if ((a%2+2*(b%2))^sign)!=r:continue
     term=N*t**l*x**a*y**b*z[j]
     if j and not b:
      pivot=[1,2,4,3][r]
      term-=n**(2-l-a)*(1-m*m)**l*(2*m)**a*z[pivot]
     g.append(term)
   yield g
def columns():
 for k,g in enumerate(basis()):
  for j in range(len(g)):
   for l in range(j+1):
    yield g[j]*g[l]*(1 if j==l else 2)*(1 if k<4 else gam)
from fractions import Fraction
def bern(F,l,r,d,degree=None):
 n=int(F.degrees()[0]) if degree is None else degree
 assert n>=F.degrees()[0] and n>=0
 den=factorial(n)*d**n
 A=[{} for j in range(n+1)]
 W=[[factorial(v)*factorial(n-v)*d**(n-j)*sum(comb(j,u)*comb(n-j,v-u)*l**(j-u)*r**u for u in range(max(0,j+v-n),min(v,j)+1)) for v in range(n+1)] for j in range(n+1)]
 for key,val in F.to_dict().items():
  for v in range(n+1):
   R=A[v];k=key[1:]
   R[k]=R.get(k,0)+int(val)*W[key[0]][v]
 return den,A
def pd(X):
 A=[row.copy() for row in X];n=len(A)
 prev=1
 for h in range(n):
  p=A[h][h]
  assert p>0
  for j in range(h+1,n):
   for k in range(h+1,n):
    t=p*A[j][k]-A[j][h]*A[h][k]
    assert not t%prev
    A[j][k]=t//prev
  prev=p
def polar(R):
 # 2x change of basis in AC, packing columns + first and - second
 result=[[[],[]],[[],[]]]
 for d in [0,1]:
  for j in range(4):
   for v in range(4):
    a,b,c,e=R[v][d::2]
    z=[2*a,b+c,b-c,2*e][j]
    parity=int(j!=1)^(v//2)
    result[d][parity].append(z)
 return result
PBASE=[rays(sig,l) for sig in [1,-1] for l in [0,1]]
R=polar([p[0] for p in PBASE]);X=polar([p[1] for p in PBASE])
r,s=R[0][0],R[1][1]
assert not any(R[0][1]+R[1][0])
assert r[0]==4*m and s[0]==-4*m*m
D=512*m**6
def Yfree(a,b,d):
 M1=8*a*m**6+32*a*m**4-8*a*m**2-32*b*m**3+8*d*m**4-32*d*m**2-8*d
 u=-(M1+m**6+m**4-m**2-1)*(16*m**3)
 v=(8*a*m**4-8*a*m*m-8*d*m*m-8*d+m**4+2*m*m+1)*(32*m**4)
 w=-(8*a*m**4+8*a*m*m+8*d*m*m-8*d-m**4-2*m*m-1)*(32*m**4)
 return [[[a*D,u],[u,v]],[[w,b*D],[b*D,d*D]]]
def weights2(params):
 Y=Yfree(*params[:3]);W=[]
 for parity in [0,1]:
  M=[[ctx.constant(0)for j in range(8)]for i in range(8)]
  for j in range(4):
   for a,b in product(range(2),repeat=2):
    M[2*j+a][2*j+b]=[1,2,2,1][j]*Y[int(j!=1)^parity][a][b]
  W.append(M)
 T=[[ctx.constant(0)for j in range(8)]for i in range(8)]
 for j,k in product(range(1,8),repeat=2):T[j][k]=D*params[3+(j-1)*7+k-1]
 C=[sum(x*y for x,y in zip(row,r))for row in W[0]]
 E=[sum(x*y for x,y in zip(row,s))for row in W[1]]
 assert sum(x*y for x,y in zip(C,r))==sum(x*y for x,y in zip(E,s))==2*N*D
 for j in range(1,8):
  T[j][0]=(C[j]-sum(T[j][k]*s[k]for k in range(1,8)))//s[0]
  T[0][j]=(E[j]-sum(T[k][j]*r[k]for k in range(1,8)))//r[0]
 T[0][0]=(C[0]-sum(T[0][k]*s[k]for k in range(1,8)))//s[0]
 assert all(sum(T[j][k]*s[k]for k in range(8))==C[j] and sum(T[k][j]*r[k]for k in range(8))==E[j] for j in range(8))
 return W,T
def buildtarget(params):
 W,T=weights2(params)
 K=-32*N*D*gam*gam*z[0]*z[0]
 for parity,d,j,k in product(range(2),range(2),range(8),range(8)):
  if W[parity][j][k]:
   K+=W[parity][j][k]*re(bar(X[d][parity][j])*X[d][parity][k])
 for j,k in product(range(8),repeat=2):
  if T[j][k]:
   K+=2*T[j][k]*re(X[0][0][j]*X[1][1][k]-X[0][1][k]*X[1][0][j])
 K*=N
 H=[W[0][j]+T[j] for j in range(8)]+[[T[l][j]for l in range(8)]+W[1][j]for j in range(8)]
 H=[row[:8]+row[9:] for row in H[:8]+H[9:]]
 return K,H
def checkblocks(vals,d,margin):
 assert all(len(x)==314 for x in vals) and len(vals)==d+1
 for v in range(d+1):
  den=factorial(d)
  weights=[factorial(v)*factorial(d-v)*sum(comb(j,u)*comb(d-j,v-u)*(-1)**(j-u) for u in range(max(0,j+v-d),min(v,j)+1))for j in range(d+1)]
  entries=iter([sum(a*b for a,b in zip(weights,col)) for col in zip(*vals)])
  for g in basis():
   n=len(g)
   A=[[0]*n for _ in range(n)]
   for j in range(n):
    for k in range(j+1):
     A[j][k]=A[k][j]=next(entries)-int(j==k)*margin*den
   pd(A)
  assert next(entries,None)==None
def checkH(H,l,r,d):
 e=24
 M=[[[0]*15 for _ in range(15)] for _ in range(e+1)]
 for i in range(15):
  for j in range(i+1):
   assert H[i][j]==H[j][i]
   if not H[i][j]:continue
   _,b=bern(H[i][j],l,r,d,e)
   for v in range(e+1):
    assert list(b[v].keys())==[(0,)*9]
    M[v][i][j]=M[v][j][i]=int(list(b[v].values())[0])
 for A in M:pd(A)
 return e+1
def check(path='all.txt',start=Fraction(1)):
 P0,H0=buildtarget([0]*52);B=list(columns());groups=0
 means=[];hcount=gcount=0
 with open(path,encoding='utf-8')as f:
  for header in f:
   l,r,d,q,margin=map(int,header.split())
   assert Fraction(l,d)==start and r>l and d>0 and margin>0
   start=Fraction(r,d)
   assert start<=Fraction(21,10)
   vals=[list(map(int,next(f).split()))for _ in range(q+1)]
   assert all(len(row)==366 for row in vals)
   checkblocks([row[52:]for row in vals],q,margin)
   gcount+=8*(q+1)
   powers=[(2*d*m-l-r)**j*(r-l)**(q-j)for j in range(q+1)]
   scale=10**13*(r-l)**q
   params=[sum(p*row[i] for p,row in zip(powers,vals)) for i in range(52)]
   P,H=buildtarget(params)
   # The construction is affine in its 52 inputs.
   P+=P0*(scale-1)
   H=[[u+v*(scale-1)for u,v in zip(row1,row2)]for row1,row2 in zip(H,H0)]
   hcount+=checkH(H,l,r,d)
   origin={'t':0,'x':0,'y':0,'z1':0,'z2':0,'z3':0,'z4':0}
   assert not P.subs(origin)
   for v in [t,x,y,*z[1:]]:assert not P.derivative(str(v)).subs(origin)
   E=P
   for p,row in zip(powers,vals):
    E-=32*D*p*sum(a*b for a,b in zip(row[52:],B))
   den,co=bern(E,l,r,d)
   cost=max(sum(abs(x)for x in row.values())for row in co)
   ratio=Fraction(16*cost*d**14,den*margin*(r-l)**q*32*512*l**6*(l*l+d*d)**4)
   assert ratio<1,ratio
   means.append(ratio)
   groups+=1
   print('interval',l,r,d,'ratio <',(int(ratio*10**6)+1),'/ 10^6',flush=True)
 print('Certified:',groups,'intervals end',start,'H controls',hcount,'G controls',gcount,'maximum error ratio <',1+int(10**6*max(means)),'/ 10^6')
 return start
if __name__=='__main__':
 if not __debug__:raise RuntimeError("Disable Python optimization")
 assert check()==2
