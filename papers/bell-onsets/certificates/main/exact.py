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
gam=1-t*t-x*x-y*y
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
