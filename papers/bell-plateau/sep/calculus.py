from taylor import *

class Jet:
    """Value, three first derivatives and the full 3 by 3 Hessian."""
    __slots__ = "v", "g", "h"

    def __init__(self, v, g=None, h=None):
        self.v = v
        self.g = [zero]*3 if g is None else g
        self.h = [zero]*9 if h is None else h

    def __neg__(a):
        return Jet(-a.v, [-x for x in a.g], [-x for x in a.h])

    def __add__(a, b):
        if isinstance(b,Jet):
            return Jet(a.v+b.v, [x+y for x,y in zip(a.g,b.g)],
                       [x+y for x,y in zip(a.h,b.h)])
        return Jet(a.v+b,a.g,a.h)

    __radd__ = __add__

    def __sub__(a, b):
        return a+(-b)

    def __rsub__(a,b):
        return b+(-a)

    def __mul__(a,b):
        if not isinstance(b,Jet):
            return Jet(a.v*b, [x*b for x in a.g], [x*b for x in a.h])
        return Jet(a.v*b.v, [a.v*y+b.v*x for x,y in zip(a.g,b.g)],
                   [a.v*b.h[p]+b.v*a.h[p]+a.g[i]*b.g[j]+a.g[j]*b.g[i]
                    for p,(i,j) in enumerate(product(range(3),repeat=2))])

    __rmul__ = __mul__

    def __truediv__(a,b):
        return Jet(a.v/b,[x/b for x in a.g],[x/b for x in a.h])

    def inv(a):
        v = one/a.v
        return Jet(v,[-x*v*v for x in a.g],
                   [2*a.g[i]*a.g[j]*v*v*v-a.h[3*i+j]*v*v
                    for i,j in product(range(3),repeat=2)])

    def partial(a,j):
        return Jet(a.g[j],a.h[3*j:3*j+3])


def mm(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]


def tr(A):
    return list(zip(*A))


def minor(A,i,j):
    return [[v for k,v in enumerate(r) if k!=j] for t,r in enumerate(A) if t!=i]


def det(A):
    if len(A)==1:
        return A[0][0]
    return sum((-1)**j*a*det(minor(A,0,j)) for j,a in enumerate(A[0]))


def adjcol(M,j):
    return [(-1)**(i+j)*det(minor(M,j,i)) for i in range(len(M))]


def times(x,V):
    return [[x*v for v in row] for row in V]


def diff(A,B):
    return [[x-y for x,y in zip(p,q)] for p,q in zip(A,B)]


def bases():
    # AC exchange times minus the three-qubit diagonal sign.
    out = []
    for sign in (-1,1):
        V = []
        for i,j,d in product(range(2),repeat=3):
            if i>j:
                continue
            e = -sign*(-1)**(i+j+d)
            if i==j and e==-1:
                continue
            v = [0]*8
            v[4*i+2*j+d] = 1
            v[4*j+2*i+d] = e
            V.append(v)
        assert len(V)==4
        out.append(tr(V))
    return out


def columns(m,b,e):
    # Raw central block, omitting the common denominator (m^2+1)^(3/2).
    h,f,z,g = (m,1),(1,-m),(m,-1),(-1,-m)
    def add(x,t,y):
        return [i+t*j for i,j in zip(x,y)]
    A,C = [add(h,-b,f),f,h],[add(z,-e,g),g,z]
    D = [h,add(f,b,h),z,add(g,e,z)]
    ids = [(i,j,d) for i,j,d in product(range(3),range(3),range(4))
           if (i==0)==(d==0) and (j==0)==(d==2)]
    return [[A[i][u]*C[j][v]*D[d][w] for i,j,d in ids]
            for u,v,w in product(range(2),repeat=3)]


def scale_rows(W,a):
    ai = a.inv() if isinstance(a,Jet) else one/a
    return [[x*q for x in row] for row,q in zip(W,(a,a,one,one,one,one,ai,ai))]


def pencils(m,a,b,K):
    W = scale_rows(columns(m,b,-b),a)
    H = mm(W,tr(W))
    invden = (m*m+1).inv()
    invden = invden*invden*invden
    T = [[(K if i==j else zero)-H[i][j]*invden
          for j in range(8)] for i in range(8)]
    V = bases()
    c = mm(mm(tr(V[0]),T),V[1])
    # The exact cross block vanishes by the signed symmetry proved in the text.
    for row in c:
        for z in row:
            x = z.v if isinstance(z,Jet) else z
            assert x.l<=0<=x.h
    return [mm(mm(tr(v),T),v) for v in V]


def jets(m,x):
    a,b,k = [Jet(x[i],[one if i==j else zero for j in range(3)])
             for i in range(3)]
    f,g = [det(M) for M in pencils(m,a,b,k)]
    # Only the value and gradient of the third expression are used.
    return f,g,f.partial(0)*g.partial(1)-f.partial(1)*g.partial(0)
