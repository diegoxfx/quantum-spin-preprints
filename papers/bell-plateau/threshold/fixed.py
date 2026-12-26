"""Exact Bernstein controls for the restriction at B. Run without -O."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
from flint import fmpz_mpoly_ctx
from math import comb
from itertools import permutations,product
ctx=fmpz_mpoly_ctx.get(('m','t','a','b','i'))
m,t,a,b,i=ctx.gens()
Z=[1,-1];I=[[1,0],[0,1]]
h=[m,1];z=[m,-1];f=[1,-m];g=[-1,-m]
def k(*z):return [x*y*w for x,y,w in product(*z)]
def add(x,y):return [u+v for u,v in zip(x,y)]
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def mul(r,A):
 B=[r*A[0],-r*A[1]]
 return [add(k(A,z,f),k(h,B,g)),add(k(A,z,h),k(z,B,h)),add(k(A,h,z),k(h,B,z))]
def form(F):
 V,B,C=F
 return [dot(V,[u*v for u,v in zip([2,2,0,0,0,0,-2,-2],V)]),dot(V,B)-dot(V,C)]
def reduce(P):return P%(i*i+1)
def gram(R):
 G=[[1+t,a+i*b],[a-i*b,1-t]]
 def entry(u,v):
  return reduce(sum(R[u][4*l+2*j+d]*R[v][4*r+2*s+d]*G[l][r]*G[j][s] for l,j,r,s,d in product(range(2),repeat=5)))
 M=[[entry(x,y) for y in range(3)]for x in range(3)]
 M[0][0]-=(1-t*t-a*a-b*b)*dot(R[0],R[0])
 return M
def calc(A=None,B=None,C=None,j=1):
 A=A or [2-m,1]; B=B or [m,2*m-1];C=C or [1,0]
 F=[mul(1,A),mul(-1,B),mul(j,C)]
 L=list(map(form,F))
 w=[(L[(i+1)%3][0]*L[(i+2)%3][1]-L[(i+2)%3][0]*L[(i+1)%3][1]) for i in range(3)]
 w=[-x for x in w]
 H=list(map(gram,F))
 M=[[sum(w[r]*H[r][x][y] for r in range(3)) for y in range(3)]for x in range(3)]
 D=reduce(sum(M[0][p]*M[1][(p+j)%3]*M[2][(p+2*j)%3]*j for p in range(3) for j in [1,-1]))
 D=dict(D.to_dict())
 assert all(not(i or a%2 or b%2 or a+b>6 or (a+b==0 and t<2))for (m,t,a,b,i) in D)
 R={}
 for (e,l,r,s,_),c in D.items():
  r,s=r//2,s//2
  R[r,s]=R.get((r,s),0)+int(c)*m**e*t**l
 # correct coefficient for B_{i,j} : comb(i,r)*comb(j,s)/(comb(3,r+s)*comb(r+s,r))
 P=[[sum(int(6*comb(i,r)*comb(j,s)//(comb(3,r+s)*comb(r+s,r)))*F*(1-t*t)**(r+s) for (r,s),F in R.items() if r<=i and s<=j) for i in range(n+1) for j in [n-i]] for n in range(4)]
 return w,P,R

from math import factorial
import numpy as np
def mat(n,l,r,d):
 return np.array([[sum(comb(k,u)*comb(n-k,i-u)*l**(k-u)*r**u for u in range(max(0,i+k-n),min(k,i)+1))*(d**(n-k))*factorial(i)*factorial(n-i) for k in range(n+1)] for i in range(n+1)],dtype=object)
def coeff(F):
 n,r=F.degrees()[:2]
 a=np.zeros((n+1,r+1),dtype=object)
 for (j,k,u,v,w),x in F.to_dict().items():
  assert not u+v+w
  a[j,k]=int(x)
 return a

def check(lo,hi,A,B,second):
 w,P,R=calc(A,B)
 star=m**4-m**3-2*m*m-m+1
 if second:
  assert w[2]==128*m*(m+1)*(m-1)**3*(m*m-3*m+1)*star
  w=w[:2]+[3*m-m*m-1]
 # P_{n,j} is six times the cubic Bernstein control on the triangle
 # a^2+b^2 <=1-t^2 at index (j,n-j,3-n). Elevate the radial degree to four.
 assert not P[0][0]%(t*t)
 polys=[P[0][0]//(t*t),*P[1]]
 polys+=[2*P[2][j]+(2-j)*P[1][0]+j*P[1][1] for j in range(3)]
 polys+=[(3-j)*P[2][min(j,2)]+j*P[2][max(0,j-1)]+P[3][j] for j in range(4)]
 size=0
 for k,F in enumerate(w+polys):
  a=coeff(F)
  C=mat(len(a)-1,lo,hi,1000)@a
  for j in (range(-16,16) if a.shape[1]>1 else [0]):
   B=C@mat(a.shape[1]-1,j,j+1,16).T
   assert B.dtype==object and all(type(x) is int for x in B.flat)
   assert np.all(B>0),(lo,k,j)
   size+=B.size
 print('OK m*1000 in',lo,hi,'strict integer controls',size,'degrees',max(F.degrees()[0] for F in polys),max(F.degrees()[1] for F in polys))
if __name__=='__main__':
 check(1000,1200,[0,1],[1,1],False)
 check(1200,2082,[2-m,1],[m,2*m-1],True)
