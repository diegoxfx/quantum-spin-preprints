from flint import fmpz_mpoly_ctx,arb,arb_mat,ctx
from itertools import product
ctx.prec=280
names='m v y a t p q i j k b0 b1 b2 b3 b4 b5 b6 ii'.split()
C=fmpz_mpoly_ctx.get(tuple(names));m,v,y,a,t,p,q,i,j,k,*xx=C.gens()
ii=xx.pop()
one=C.constant(1);zero=C.constant(0)
def mod(z):return z%(ii*ii+1)
def re(z):return mod(z).subs({'ii':0})
def bar(z):return 2*re(z)-z
Z=[1,-1];h=[m,1];z=[m,-1];f=[1,-m];g=[-1,-m]
def col(s,l):
 A=[int(l==0),int(l==1)];B=[s*A[0],-s*A[1]]
 V=[];D=[];T=[]
 for b,c,d in product(range(2),repeat=3):
  L=A[b]*z[c]*f[d]+h[b]*B[c]*g[d]
  J=(A[b]*z[c]+z[b]*B[c])*h[d]
  W=(A[b]*h[c]+h[b]*B[c])*z[d]
  V.append(L);D.append(J-W);T.append(2*L+(p+ii*q)*J+(-p+ii*q)*W)
 return V,D,T
def gram(a,t):return [[a*a,ii*t*a],[-ii*t*a,1+t*t]]
G,N=gram(a,t),gram(v,y)
cols=[col(s,l)for s in [1,-1]for l in [0,1]]
def form(q):

 coeff=[[[sum(q[4*e+b]*cols[b][j][r]for b in range(4)) for r in range(8)]for j in range(3)]for e in range(2)]
 den=a*a*v*v
 F=zero
 for e in range(2):
  V,D,T=coeff[e]
  for l in range(8):
   F+=4*den*V[l]*((1-i*(Z[l//4]+Z[(l//2)%2])-k*(Z[l%2]+Z[e]))*V[l]-j*D[l])
   for s in range(2):
    for o in range(8):
     F-=re(bar(T[l])*coeff[s][2][o]*G[l//4][o//4]*G[(l//2)%2][(o//2)%2]*N[l%2][o%2]*N[e][s])
 return F
P=form([xx[0],xx[1],zero,zero,zero,zero,xx[2],one])+form([zero,zero,xx[3],xx[4],xx[5],xx[6],zero,zero])
start='2.06898106976922 .681327854268614 .058668340899099 1.5971777055924 .560533853424021 .678005967679009 .6240524146657 -4.44990901220986 4.0233363637522 .355259570922553'.split()
vec='-.02117969 .28012325 .37331771 .3329 .4559 .0193 -.2844'.split()
def eval_polys(p):
 return [[(int(x),[(j,int(a))for j,a in enumerate(k)if a])for k,x in f0.to_dict().items()]for f0 in p]
def values(p,r):
 powers=[[x**j for j in range(6)]for x in r]
 def val(y):
  s=arb(0)
  for c,k in y:
   a=arb(c)
   for j,i0 in k:a*=powers[j][i0]
   s+=a
  return s
 return list(map(val,p))
eq=[P]+[P.derivative(o)for o in names[1:-1]]
grad=eval_polys(eq);jac=eval_polys([f0.derivative(o)for f0 in eq for o in names[:-1]])
def fun(r):return arb_mat(17,1,values(grad,r))
def diff(r):return arb_mat(17,17,values(jac,r))
def init():
 r=[arb(x)for x in start]+[arb(x)/arb('.44283051') for x in vec]
 for l in range(9):
  s=diff(r).solve(fun(r))
  r=[(x-y).mid()for x,y in zip(r,s.entries())]
 return r
