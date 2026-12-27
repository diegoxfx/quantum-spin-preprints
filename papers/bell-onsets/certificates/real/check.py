"""Tangent certificate for the four-sign real completion. Run with python -B."""
from itertools import combinations_with_replacement as cw, product
from pathlib import Path
import numpy as np
from flint import arb, arb_mat, ctx

ctx.prec = 224

def arr(x):
    return np.array(x, dtype=object)

def eye(n):
    return arr([[arb(int(i == j)) for i in range(n)] for j in range(n)])

def inv(A):
    return arr(arb_mat(A.tolist()).inv().tolist())

def outer(x):
    return np.outer(x, x)

def kron(x, y, z):
    return np.kron(np.kron(x, y), z)

def small(A):
    assert all(abs(v) < arb("1e-40") for v in A.flat)

r = (1 + arb(17).sqrt()) / 2
m = (r + (r*r - 4).sqrt()) / 2
n = 1 + m*m
h, f, z, g = arr([[m, 1], [1, -m], [m, -1], [-1, -m]]) / n.sqrt()
Z = arr([[1, 0], [0, -1]])
I = eye(2)
Dp = arr([h, f, z, g]).T
Dm = arr([h, f, -z, -g]).T
A = arr([h, f, h]).T
C = arr([z, g, z]).T
mu = arb(1)/10
dA = arr([-f-mu*h, 0*h, 0*h]).T
dC = arr([g-mu*z, 0*h, 0*h]).T
dD = arr([mu*h, h, mu*z, -z]).T

pairs = lambda k: list(cw(range(k), 2))
keys = [(a,b,c,d,e,j) for a,b in pairs(3) for c,d in pairs(3)
        for e,j in pairs(4) if ((a==0) != (b==0)) == ((e==0) != (j==0))
        and ((c==0) != (d==0)) == ((e==2) != (j==2))]
a,b,c,d,e,j = np.array(keys).T
triples = [(i,k,l) for i,k,l in product(range(3),range(3),range(4))
           if (i==0)==(l==0) and (k==0)==(l==2)]
ci = np.array([[keys.index(tuple(sorted((i,o))+sorted((k,p))+sorted((l,s))))
                for o,p,s in triples] for i,k,l in triples])
assert (len(keys), len(triples)) == (116,12)

def mom(X,Y,D):
    return X[a,b]*Y[c,d]*D[e,j]

def dmom(X,Y,D,dX,dY,dD):
    return mom(dX,Y,D) + mom(X,dY,D) + mom(X,Y,dD)

def dgram(X,dX):
    return dX.T@X+X.T@dX-X.T@Z@X

R0 = mom(A.T@A,C.T@C,Dm.T@Dm)
R1 = -dmom(A.T@A,C.T@C,Dp.T@Dp,dgram(A,dA),dgram(C,dC),dD.T@Dp+Dp.T@dD)
W0 = arr([kron(A[:,i],C[:,k],Dp[:,l]) for i,k,l in triples]).T
V = n*arr([kron(u,z,f)+kron(h,s*Z@u,g) for s in (1,-1) for u in I]).T
J = W0.T@V/2
U = arr([[2-m,1,0,0],[0,0,m,2*m-1]])
chi = U@J.T
H = chi@R1[ci]@inv(R0[ci]+J@J.T)
small(R0[ci]@J)
small(chi@R1[ci]@J)
small(H@R0[ci]-chi@R1[ci])

def psi(x,y,w):
    return arr([x[i]*y[k]*w[l] for i,k,l in triples])

def lift(p):
    return arr([p[1],*p])

def cross(x,y):
    return np.outer(x,y)+np.outer(y,x)

def generic(p,q,u):
    x, y, w = lift(p), lift(q), Dm.T@u
    Psi = psi(x,y,w)
    K = Dp.T@inv(chi@arr([psi(x,y,t) for t in Dp]).T)
    def deriv(dx,dy,target):
        dw = K@(target-chi@(psi(dx,y,w)+psi(x,dy,w)))
        return dmom(outer(x),outer(y),outer(w),cross(x,dx),cross(y,dy),cross(w,dw))
    u0 = eye(3)[0]
    return (mom(outer(x),outer(y),outer(w)), deriv(0*u0,0*u0,H@Psi),
            deriv(u0,0*u0,0*I[0]), deriv(0*u0,u0,0*I[0]))

grid = arr([[1,-1],[1,2],[2,1]])
X,B,L,R = arr([generic(*t) for t in product(grid,repeat=3)]).transpose(1,2,0)
c0 = arr([arb(4),arb(1),arb(1)])/9
weights = kron(c0,c0,c0)
small(X@weights-R0)
indices = [23,40,13,26,41,14,16,49,5,42,20,50,17,12,39,8,31,11,48,15,
           38,53,32,10,2,33,9,47,30,29]
D = np.column_stack((L,R))[:,indices]

def correct(row):
    *v,k,l = row
    v = arr([arb(t)/1000 for t in v])
    assert (0<=k<l<3) or (3<=k<l<6) or (6<=k<l<10)
    def F(v):
        return chi@psi(v[:3],v[3:6],v[6:])
    b0 = F(v)
    L0 = arr([F(v+t)-b0 for t in eye(10)[[k,l]]]).T
    v[[k,l]] -= inv(L0)@b0
    small(F(v))
    return mom(outer(v[:3]),outer(v[3:6]),outer(v[6:]))

data = Path(__file__).with_name("rays.txt").read_text().splitlines()
Q = arr([correct(list(map(int,line.split()))) for line in data]).T
T = arr([(chi@t[ci]).ravel() for t in eye(116)]).T
Afull = np.column_stack((X,D,Q,np.delete(T,7,axis=0).T))
assert Afull.shape == (116,116)
rhs = R1-B@weights
small(T@rhs)
small(T@Afull[:,:93])
F = arb_mat(Afull.tolist())
inverse = arr(F.inv().tolist())
small(inverse@Afull-eye(116))
answer = arr(F.solve(arb_mat(rhs.reshape(-1,1).tolist())).tolist()).ravel()
small(answer[93:])
assert all(arb('0.00052') < v < 25 for v in answer[57:93])
assert all(v.is_finite() for v in answer)
print('Min weight',min(answer[57:93]),'max',max(answer[57:93]))
print('116 by 116 verified. Max absolute coefficient',max(abs(v) for v in answer))
