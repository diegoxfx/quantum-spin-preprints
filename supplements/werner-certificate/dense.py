"""Exact dense check at m=1. A deliberately indefinite Hermitian Q."""
import sys
sys.dont_write_bytecode=True
import blocks as v
from itertools import permutations,product
from collections import defaultdict
if not __debug__: raise RuntimeError("Remove -O")
O=list(product(range(3),repeat=2))
# x,y are respectively defining and conjugate input on each matched sector.
basis=list(product(range(2),O,O))
idx={x:i for i,x in enumerate(basis)}
def fund(u):
    a,x,o=u
    return (a,(x[1],x[0]) if a==0 else x,o)
def diagram(u,w):
    a,(x,y),o=fund(u)
    b,(X,Y),p=fund(w)
    pos=(x,*o,Y)
    neg=(X,*p,y)
    return sum((1+24*(2*a+b)+i)**2 for i,t in enumerate(permutations(neg)) if t==pos)
D=v.Mat([[diagram(u,w) for w in basis] for u in basis])
Q=D+D.transpose()
G=v.Mat([[Q[idx[a,x,p],idx[b,y,o]] for b,y,p in basis] for a,x,o in basis])
assert Q!=G
direct=(1,False,v.R(2),v.R(3))
trans=(1,True,v.R(7),v.R(-5))
pairs=[(direct,trans),(trans,direct)]
def jentry(u,w):
    a,x,o=u
    b,y,p=w
    if a!=b:return 0
    r=1
    for (_,tr,c,d),i,j,k,l in zip(pairs[a],x,y,o,p):
        r*=c*(i==j and k==l)+d*((i==l and j==k) if tr else (i==k and j==l))
    return r
J=v.Mat([[jentry(u,w) for w in basis] for u in basis])
def vec(w,t,a,dual=False):
    values=defaultdict(int)
    for (x,y,o),c in v.poly(w,t).items():
        for i in ([None] if t[0] else range(3)):
            j,k=(x.index(1),y.index(1)) if t[0] else (i,i)
            if dual:j,k=2-k,2-j
            out=tuple(2-b for b in o) if dual else o
            values[idx[fund((a,(j,k),out))]]+=c
    return [values[i] for i in range(len(basis))]
weights=sorted({w for l in range(2) for w in v.weights(l)})
blocks={}
for w in weights:
    ts=[t for t in v.types(w) if t[0]<=1]
    keys=list(product(range(2),ts))
    H=v.Mat([vec(w,t,a) for a,t in keys])
    B=v.blockdiag([v.form_block(w,L,M,1)[1] for L,M in pairs])
    assert H*J*H.transpose()==B
    blocks[w]=(H*Q*H.transpose(),{k:i for i,k in enumerate(keys)})
checked=0
for w,(f,loc) in blocks.items():
    A=v.Mat([vec(w,t,a,True) for a,t in loc])
    target=A*G*A.transpose()
    flips={t:v.flip(w,t) for a,t in loc}
    for (a,t),i in loc.items():
        for (b,u),j in loc.items():
            result=0
            for (z,p,q),c in v.tensor_coeff(flips[t],flips[u]).items():
                m,k=blocks[z]
                result+=c*m[k[a,p],k[b,q]]
            assert result==target[i,j]
            checked+=1
print("PASS dense 162 x 162, J and output transpose entries checked per matrix:",checked)
