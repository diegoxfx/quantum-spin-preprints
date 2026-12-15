from fractions import Fraction as F
from math import comb, lcm


class Poly(dict):
    def __add__(self, other):
        t=Poly(self)
        for i,c in poly(other).items():
            t[i]=t.get(i,0)+c
        return t
    __radd__=__add__
    def __neg__(self):return Poly({i:-c for i,c in self.items()})
    def __sub__(self,p):return self+(-p)
    def __rsub__(self,p):return (-self)+p
    def __mul__(self,p):
        t=Poly()
        for (i,j),c in self.items():
            for (a,b),r in poly(p).items():
                ix=i+a,j+b
                t[ix]=t.get(ix,0)+c*r
        return t
    __rmul__=__mul__

def poly(x):return x if isinstance(x,Poly) else Poly({(0,0):F(x)})

def bern(p):
    assert all(i<=4 and j<=3 for i,j in p)
    v=[sum(a*F(comb(k,i)*comb(l,j),comb(4,i)*comb(3,j))
           for (i,j),a in p.items())
       for k in range(5) for l in range(4)]
    m=lcm(*(a.denominator for a in v))
    return tuple(int(a*m) for a in v)

def split(v,axis):
    n=3 if axis else 4
    stride=1 if axis else 4
    w=[[],[]]
    for k in range(20):
        i=k//stride%(n+1)
        start=k-i*stride
        w[0].append(sum(comb(i,j)*v[start+j*stride] for j in range(i+1))<<(n-i))
        w[1].append(sum(comb(n-i,j-i)*v[start+j*stride] for j in range(i,n+1))<<i)
    return w

def cover(boxes,level=0):
    if any(all(min(p)>=0 for p in group) for group in boxes):return 1
    assert level<28
    bs=[group for group in boxes if all(max(p)>=0 for p in group)]
    left=[];right=[]
    for group in bs:
        a,b=zip(*(split(p,level%2) for p in group))
        left.append(a);right.append(b)
    return 1+cover(left,level+1)+cover(right,level+1)

y=Poly({(1,0):1})
d=Poly({(0,1):2,(0,0):-1})
T=F(9,8)
boxes=[(bern(T*T*(1+y)-2*(1-d*d)),),
       (bern(2*(T-1)-y*(1+d)),)]
for l,m in [(F(1),F(1)),(F(9,10),F(109,100))]:
    assert l*l+m*m<=2
    for z in (F(k,100) for k in [40,45,50,55,57,58,59,60,61,62,63,64]):
        W=z*(1-y*y)
        A=T*m*(z-y)
        L=T*(1-z*z)*y
        D=(1+d)*W-A
        P=T*l*(1+z)*(1+d)*W*L-(1-d)*(A*L*(1+z)+2*l*D*D)
        boxes.append((bern(A),bern(D),bern(P),bern(T*T*(1+y)-(1+z)*(1-d*d))))

print(cover(boxes))
