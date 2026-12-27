from sympy import QQ
from math import comb
F=QQ.frac_field("q")
q,=F.gens
c=(1-q*q)/(1+q*q)
s=2*q/(1+q*q)
k=(1+c)/2
l=1-k
e=s**4/4
R=1+e
gi=e*(2+e)/R**2
delta=s*s+c*c*gi
w=c*gi/delta
ze=c+2*c*w-2*c**3*e/(R**3*delta)
def positive(x):
 assert x
 for f in [x.numer,x.denom]:
  cs=[f.get((j,),QQ(0)) for j in range(f.degree()+1)]
  while cs[0]==0:cs.pop(0)
  sg=1 if cs[0]>0 else -1
  d=len(cs)-1
  for i in range(d+1):
   assert sum(cs[j]*comb(i,j)*4**(i-j)/comb(d,j) for j in range(i+1))*sg>0
  if f is x.numer:sg0=sg
  else:assert sg0==sg
positive(1-w*w)
positive(1-ze*ze-s**4)
print('Mixed weights verified.')
