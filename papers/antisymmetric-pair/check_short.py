"""Short diagonal strategies. Standard Python 3."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Run without -O")

def one(x,y,u,v):
 if x<=u or u==0 or v==0:return 0
 L,H=0,100001
 while H-L>1:
  m=(L+H)//2
  p=Q(m,100000)
  if (x-u)*(y-p*v)>=p*p*u*v:L=m
  else:H=m
 return u+Q(L,100000)*v
def solve(a,splits):
 def play(i,x,y,u,v):
  if i not in splits:
   return max(min(x,u),min(y,v),one(x,y,u,v),one(y,x,v,u),one(u,v,x,y),one(v,u,y,x))
  A,B,P=splits[i]
  assert 0<=A<=1 and 0<=B<=1 and 0<P<1
  return play(2*i,P*u,P*v,A*x,B*y)+play(2*i+1,(1-P)*u,(1-P)*v,(1-A)*x,(1-B)*y)
 assert 0<a<1
 return 4*play(1,Q(1),Q(1),Q(1),a)/(3+a)

def check(D,b,rows,target):
 splits={i:tuple(Q(z,D) for z in row) for i,*row in rows}
 assert len(splits)==len(rows) and all(1<=i<16 for i in splits)
 score=solve(Q(b,D),splits)
 print(len(rows),"nodes:",score,float(score))
 assert score>Q(target)
 if len(rows)==10:assert score==Q(40161632312511898043501901,29729500000000000000000000)
check(10000,5385,[
 (1,5484,7082,4575),
 (2,8421,4059,7283),
 (3,5479,2091,6556),
 (4,2415,1138,2863),
 (6,3025,6091,2602),
 (7, 614,6047,2912),
 (9,1325,10000,2126),
],"1.35037")
check(100000,56754,[
 (1,43057,27483,52004),
 (2,52417,19879,63256),
 (3,77250,33034,66756),
 (4,30809,62103,26372),
 (5, 6849,61955,29589),
 (6,72607,86776,68069),
 (7, 8319,27649,36835),
 (12,87628,    0,80130),
 (14,35029,68681,73475),
 (15,33804,91625,69833),
],"1.35090")
