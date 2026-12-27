"""Upper obstruction via direct Kronecker products; no individual minor polynomials."""
from flint import arb,arb_mat,acb,acb_mat,ctx
from math import comb
def kp(A,B):
 return acb_mat([[x*y for x in ra for y in rb]for ra in A.tolist()for rb in B.tolist()])
def tr(A,B,C):return kp(kp(A,B),C)
def colpack(cols):return acb_mat([[c[j,0]for c in cols]for j in range(cols[0].nrows())])
def gram(a,t):return acb_mat([[a,acb(0,t)],[acb(0,-t),(1+t*t)/a]])
def dagger(A):return A.conjugate().transpose()
def real(A):
 return arb_mat([[z.real for z in row]for row in A.tolist()])
def difference(r,m):
 _,v,y,a,t,p,q,i,j,k,*_=r
 G=gram(a,t);N=gram(v,y)
 I=acb_mat([[1,0],[0,1]]);Z=acb_mat([[1,0],[0,-1]])
 h=acb_mat([[m],[1]]);l=Z*h
 f=acb_mat([[1],[-m]]);g=-Z*f
 V=[];B=[];E=[]
 for s in [1,-1]:
  for u in (0,1):
   x=acb_mat([[1-u],[u]]);z=s*Z*x
   V.append(tr(x,l,f)+tr(h,z,g))
   B.append((tr(x,l,h)+tr(l,z,h))/2)
   E.append((tr(x,h,l)+tr(h,z,l))/2)
 V,B,E=map(colpack,(V,B,E))
 C=dagger(V)*V
 T=V+acb(p,q)*B+acb(-p,q)*E
 dG=dagger(V)*(tr(Z,I,I)+tr(I,Z,I))*V
 db=dagger(V)*(B-E)+dagger(B-E)*V
 dn=dagger(V)*tr(I,I,Z)*V
 return real(kp(I,C-i*dG-j*db-k*dn)-k*kp(Z,C)-kp(N,dagger(T)*tr(G,G,N)*T))
def coeffs(r,a,b):
 # polynomial degree at most four. Direct exact interpolation on five nodes at 0,1,2,3,4
 M=arb_mat([[comb(4,k)*j**k*(4-j)**(4-k) for k in range(5)]for j in range(5)])
 Y=arb_mat([difference(r,a+(b-a)*j/4).entries()for j in range(5)])*256
 for row in M.solve(Y).tolist():yield arb_mat(8,8,row)
def pos(V):
 return [arb_mat([row[:d]for row in V.tolist()[:d]]).det()for d in range(1,V.nrows()+1)]
def checkroot(r,high="3"):
 base,*others=coeffs(r,r[0],arb(high))
 X=arb_mat([[v]for v in r[10:12]+[0,0,0,0,r[12],1]])
 Y=arb_mat([[v]for v in [0,0]+r[13:]+[0,0]])
 for u in (X,Y):assert all(v.contains(0)for v in (base*u).entries())
 # Leading submatrices within disjoint blocks. Kernels through the stationarity equations.
 for idx in [[0,1,6,7],[2,3,4,5]]:
  m=arb_mat([[base[j,k] for j in idx]for k in idx])
  assert all(x>0 for x in pos(m)[:3]) and pos(m)[-1].contains(0)
 for j,M in enumerate(others):
  vals=pos(M);print('control',j+1,min(float(x) for x in vals))
  assert all(x>0 for x in vals)
 print('strict on (m0, '+high+']')
if __name__=='__main__':
 from algebra import certify
 r=certify()
 checkroot(r)
