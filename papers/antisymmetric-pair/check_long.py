"""Exact checks for the long diagonal strategy. Python 3.9+."""
from fractions import Fraction as Q
from math import lcm
from sys import argv
if not __debug__: raise RuntimeError("Run without -O")
with open(argv[1]) as f:
 n=int(next(f)); rows={}
 for line in f:
  i,j,k,a,b,c=map(int,line.split())
  assert (i,j,k) not in rows
  rows[i,j,k]=a,b,c
assert n==84 and len(rows)==30259
W=2*n+1
S=[(1+Q(abs(i-n),n))**(1 if i>=n else -1) for i in range(W)]
X=[min(Q(j,n),Q(1)) for j in range(W)]
Y=X[::-1]
def canon(i,j,k):
 return (i,j,k) if k>=n else (i,2*n-j,2*n-k)
def point(t):
 assert 0<=t<=W*W
 if t==W*W:return Q(0),Q(0)
 i,j=divmod(t,W)
 return S[i]*X[j],S[i]*Y[j]
def area(a,b,c):
 return (a[0]-c[0])*(b[1]-c[1])-(a[1]-c[1])*(b[0]-c[0])
def match(x,y,u,v):
 # Spend on the larger passive coordinate first.
 if v>u:x,y,u,v=y,x,v,u
 if not u:return Q(0)
 a=min(x,u)
 return a+min(y,v*(1-a/u))
def stop(x,y,u,v):
 return max(match(x,y,u,v),match(u,v,x,y))
D=10**12
idx={p:t for t,p in enumerate(rows,1)}
values=[D]
rules=[]
for (i,j,k),tri in rows.items():
 assert 0<=i<W and 0<=j<W and n<=k<W
 p=point(i*W+j)
 u,v=X[k],Y[k]
 values.append(int(D*stop(*p,u,v)))
 a,b,c=map(point,tri)
 det=area(a,b,c)
 assert det!=0
 P=area(p,b,c)/det;B=area(a,p,c)/det;R=1-P-B
 assert min(P,B,R)>=0
 assert P*a[0]+B*b[0]+R*c[0]==p[0]
 assert P*a[1]+B*b[1]+R*c[1]==p[1]
 q=[]
 for t,w in zip(tri,(P,B,R)):
  h,l=divmod(t,W)
  if canon(h,l,k) in idx:q.append((idx[canon(h,l,k)],w))
  elif t<W*W and canon(2*n-h,k,l) in idx:q.append((idx[canon(2*n-h,k,l)],w*S[h]))
  else:q.append((0,w*stop(*point(t),u,v)))
 (ia,wa),(ib,wb),(ic,wc)=q
 den=lcm(wa.denominator,wb.denominator,wc.denominator)
 rules.append((ia,int(den*wa),ib,int(den*wb),ic,int(den*wc),den))
root=idx[n,n,n]
print("rows",len(rows))
for step in range(1,151):
 old=values
 values=[D]+[max(old[j],(a*old[x]+b*old[y]+c*old[z])//d)
             for j,(x,a,y,b,z,c,d) in enumerate(rules,1)]
 if step in (10,20,30,40,50,75,100,125,150):print(step,values[root],values[root]/D,flush=True)
 if step==125:assert values[root]>=1355004416245
assert values[root]>=1355004437477
