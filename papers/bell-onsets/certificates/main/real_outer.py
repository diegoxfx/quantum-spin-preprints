"""Real outer metric test, with complex label and shears. Integer arithmetic."""
from itertools import product
from math import comb,factorial
from pathlib import Path
from flint import fmpz_mat,fmpz_poly
import cholesky as ch
from cholesky import m,one,zero,gam,x,t,u,z,v,w

def real_outer(P):return P.subs({'y':0})
def mono(P):
 q=fmpz_poly()
 for k,a in P.to_dict().items():
  assert not any(k[1:])
  q[k[0]]=a
 return q

def label():
 # V and B-E with the latter doubled, then the three real rays
 V=[];D=[]
 rows=list(product(range(2),repeat=3))
 for sign,col in product([1,-1],[0,1]):
  A=[int(i==col) for i in range(2)]
  C=[sign*A[0],-sign*A[1]]
  h,r,f,g=ch.h,ch.r,ch.f,ch.g
  V.append([A[i]*r[j]*f[k]+h[i]*C[j]*g[k] for i,j,k in rows])
  D.append([(A[i]*r[j]+r[i]*C[j])*h[k]-(A[i]*h[j]+h[i]*C[j])*r[k] for i,j,k in rows])
 rays=[[2-m,one,zero,zero],[zero,zero,m,2*m-1],[one,zero,zero,zero]]
 def apply(P,a):return [sum(a[i]*P[i][j] for i in range(4))for j in range(8)]
 C=[];G=[];N=[];H=[]
 for a in rays:
  Y=apply(V,a);B=apply(D,a)
  C.append(sum(r*r for r in Y))
  G.append(sum((2-2*i-2*j)*r*r for r,(i,j,k) in zip(Y,rows)))
  N.append(sum((1-2*k)*r*r for r,(i,j,k) in zip(Y,rows)))
  H.append(sum(r*y for r,y in zip(Y,B)))
 W=[H[(j+1)%3]*G[(j+2)%3]-H[(j+2)%3]*G[(j+1)%3]for j in range(3)]
 assert all(sum(q*g for q,g in zip(W,B))==0 for B in (G,H,N))
 P=m**4-m**3-2*m*m-m+1
 assert W[2]==128*m*(m+1)*(m-1)**3*(m*m-3*m+1)*P
 assert mono(P)(2)<0
 a=2068600;b=2081020;d=10**6
 assert sum(int(x)*a**j*d**(4-j) for j,x in enumerate(mono(P)))<0
 assert sum(int(x)*b**j*d**(4-j) for j,x in enumerate(mono(P)))>0
 change=[90*W[0]*C[1],-90*W[0]*C[0],zero]
 out=[]
 for sign in (1,-1):
  weights=[100*C[1]*W[j]+sign*change[j] for j in range(3)]
  for p in [C[1],*weights[:2]]:
   assert all(k>0 for k in bern([mono(p)])[0].entries())
  out.append([[sum(vv*e[i]*e[j]for vv,e in zip(weights,rays))for j in range(4)]for i in range(4)])
 return out

def bern(polys):
 # Simultaneous Bernstein controls multiplied by n! * d**n
 n=max(p.degree()for p in polys)
 a,b,d=2068600,2081020,1000000
 def power(i,k):
  return factorial(i)*factorial(n-i)*d**(n-k)*sum(
    comb(k,j)*comb(n-k,i-j)*a**(k-j)*b**j for j in range(max(0,i+k-n),min(i,k)+1))
 A=fmpz_mat([[power(i,k) for k in range(n+1)]for i in range(n+1)])
 return A*fmpz_mat([[int(p[k])for p in polys] for k in range(n+1)]),n

def groups():
 for a,d in product(range(2),repeat=2):
  for G in ch.cbases(a,d):
   A=list(map(real_outer,G))
   keys=sorted(set(k[1:]for f in A for k in f.to_dict()))
   out=[];M=[]
   for p in A:
    vals=p.subs({'m':2}).to_dict()
    row=[vals.get((0,)+k,0)for k in keys]
    if row and fmpz_mat(M+[row]).rank()>len(M):out.append(p);M.append(row)
   if out:yield a,d,out

def target():
 H=label()
 P=zero
 coeffs=iter(ch.ctargets())
 for ix in ch.idx:
  for i,j in enumerate(ix):
   for k in ix[:i+1]:
    r=next(coeffs)
    if j//4==k//4:P+=r*H[j//4][j%4][k%4]
 return real_outer(P)

def check():
 G0=sum([B for a,d,B in groups() if a==d==0],[])
 G1=sum([B for a,d,B in groups() if a==d==1],[])
 assert all(p in G0 for p in [real_outer(gam)*(1-u*u)*z[0],real_outer(gam)*v*z[0],2*m*(t-1)*w*z[0]])
 assert all(p in G1 for p in [2*t*u*z[0],x*u*z[0]])
 for j in range(1,5):
  assert any(p.subs({'t':0,'x':0})in [m*u*z[j],-m*u*z[j]] for p in G1)
 T=target()
 p=Path(__file__).resolve().with_name('real-outer.txt')
 polys=[fmpz_poly(list(map(int,s.split())))for s in p.read_text().splitlines()]
 assert len(polys)==1655
 factor=polys.pop()
 assert factor==fmpz_poly([0,0,0,95793224400000])
 controls,n=bern(polys)
 assert n==33
 def embed(f):
  return ch.ctx.from_dict({(j,)+(0,)*12:int(v) for j,v in enumerate(f) if v})
 remainder=embed(factor)*T
 start=0;dims=[];counts=0
 for a,d,G in groups():
  D=len(G);dims.append(D)
  for k in range(n+1):
   Q=fmpz_mat([[controls[k,start+max(i,j)*(max(i,j)+1)//2+min(i,j)]for i in range(D)]for j in range(D)])
   coeff=Q.charpoly()
   assert all(coeff[D-j]*(-1)**j>0 for j in range(D+1)),(a,d,D,k)
   counts+=1
  B=zero
  for i,X in enumerate(G):
   for j,Y in enumerate(G[:i+1]):
    B+=embed(polys[start])*X*Y*(1 if i==j else 2)
    start+=1
  remainder-=real_outer(gam)**a*B
 assert start==len(polys) and not remainder
 assert dims==[25,23,19,20,16,16,13,14,7,8,6,7,6,6,5,5]
 print('Exact identity verified with',len(polys),'entries and',counts,'positive controls.')
if __name__=='__main__':
 assert __debug__
 check()
