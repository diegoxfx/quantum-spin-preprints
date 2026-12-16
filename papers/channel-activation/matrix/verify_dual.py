"""Excludes any improvement >= 1.5e-7 within the one-dimensional vs 15 split."""
from verify_matrix import *
M=build(q(9876906,10**6),q(27424134,10**6),q(-11472455,10**9))
t=q(9440989,10**7)
eps=q(25,10**7)
S={5,8,3,7,2,11}
p=[(1-t)/16+t*int(i in S)/6 for i in K]
g=[sum(p[i]*chi(i,j) for i in K) for j in K]
v=col(lambda j:g[j])
b=mat(lambda i,j:int(i==j)+g[i^j]*M[i-1,j-1])
y=b.solve(v)
one=col(lambda j:1)
z=[]
for i in K:
 l=(M+mat(lambda j,k:int(j==k)*p[i]/p[i^j])).solve(one)
 z.append(col(lambda j:l[j-1,0]/y[j-1,0]))
mean=sum((z[i]*p[i] for i in K),Mat(15,1))
z=[v+(l-mean)*(1-eps) for l in z]
assert sum((z[i]*p[i] for i in K),Mat(15,1))==v
C=mat(lambda i,j:g[i^j])-sum((z[i]*z[i].transpose()*p[i] for i in K),Mat(15,15))
for n in J:
 assert Mat([r[:n] for r in C.tolist()[:n]]).det()>0
slack=min(1-sum(z[i][j-1,0]**2*p[i]**2/p[i^j] for i in K) for j in J)
assert slack>0
print('t',t,'dual verified; min scalar slack',float(slack))
