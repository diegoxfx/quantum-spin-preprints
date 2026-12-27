"""Exact real separable completion above the threshold for rational m.

Usage: python -B rational.py 21/10 3 4
Requires NumPy and python-flint. No floating-point arithmetic.
"""
from itertools import combinations_with_replacement as cw, product, count
import sys
import numpy as np
from flint import fmpq as Q, fmpq_mat as Mat


def arr(x):
    return np.array(x, dtype=object)


def I(n):
    return arr([[Q(i == j) for j in range(n)] for i in range(n)])


def inv(M):
    return arr(Mat(M.tolist()).inv().tolist())


def pivots(M):
    E, rank = Mat(M.tolist()).rref()
    return [next(j for j in range(E.ncols()) if E[i,j]) for i in range(rank)]


def sq(x):
    return np.outer(x,x)


def cross(x,y):
    return np.outer(x,y)+np.outer(y,x)


def lift(p):
    return arr([p[1],p[0],p[1]])


# All 116 sign keys, including the repeated balanced entries.
def pairs(k):
    return list(cw(range(k),2))


keys = [(a,b,c,d,e,j) for a,b in pairs(3) for c,d in pairs(3)
        for e,j in pairs(4) if ((a==0) != (b==0)) == ((e==0) != (j==0))
        and ((c==0) != (d==0)) == ((e==2) != (j==2))]
a,b,c,d,e,j = np.array(keys).T
Id = I(3)[a,b]*I(3)[c,d]*I(4)[e,j]
powers = [sum((e==0,e==2,j==0,j==2)) - sum((a==0,b==0,c==0,d==0))
          for a,b,c,d,e,j in keys]
assert len(keys)==116 and all(i%2==0 for i in powers)


def mom(X,Y,D):
    return X[a,b]*Y[c,d]*D[e,j]


def ray(p,q,w):
    return mom(sq(lift(p)),sq(lift(q)),sq(w))


def mixed(v):
    p,q = v[2:],v[:2]
    return ray(p,q,arr([1/p[1],0,1/q[1],0]))


def pure(k,u,s):
    p = arr([s,Q(1)])
    if k==0:
        return ray(p,u,I(4)[0])
    return ray(u,p,I(4)[2])


def factor(S):
    # Rational LDL^t followed by two-column changes preserving the sum.
    d,V = [],[]
    R = S.copy()
    for k in range(4):
        x = R[:,k]
        assert x[k]>0
        d.append(x[k])
        V.append(x/x[k])
        R = R-d[-1]*sq(V[-1])
    for k in (1,3):
        for i in range(4):
            if V[i][k]:
                continue
            j = next(j for j,v in enumerate(V) if v[k])
            r = d[i]/d[j]
            for t in count(1):
                x = V[i]+t*V[j]
                y = V[j]-t*r*V[i]
                if all(not (V[i][l] or V[j][l]) or (x[l] and y[l])
                       for l in (1,3)):
                    break
            V[i],V[j] = x,y
            d[i] /= 1+t*t*r
            d[j] /= 1+t*t*r
    assert all(v[1] and v[3] for v in V)
    assert (S == sum(u*sq(v) for u,v in zip(d,V))).all()
    return d,V


def construct(m):
    assert m>1 and m**4-m**3-2*m*m-m+1>0
    n = 1+m*m
    h,f,z,g = arr([[m,1],[1,-m],[m,-1],[-1,-m]])
    A,C = arr([h,f,h]).T,arr([z,g,z]).T
    D,B = arr([h,f,z,g]).T,arr([h,f,-z,-g]).T
    Z = arr([[Q(1),0],[0,Q(-1)]])
    zero = 0*h
    dA,dC,dD = (arr([-f,zero,zero]).T,arr([g,zero,zero]).T,
                arr([zero,h,zero,-z]).T)

    def trial(t):
        X,Y,W = A+t*dA,C+t*dC,D+t*dD
        G = arr([[1-t,0],[0,1/(1-t)]])
        # The two free squared moduli agree, and their derivative is zero.
        rho = (X[:,0]@G@X[:,0])/(h@G@h)
        assert rho == (Y[:,0]@G@Y[:,0])/(z@G@z)
        return mom(X.T@G@X,Y.T@G@Y,W.T@W)*arr([rho**(k//2) for k in powers])/n**3

    def dg(X,dX):
        return dX.T@X+X.T@dX-X.T@Z@X

    R0 = 2*Id-trial(Q(0))
    tangent = -(mom(dg(A,dA),C.T@C,D.T@D)+mom(A.T@A,dg(C,dC),D.T@D)
                +mom(A.T@A,C.T@C,dD.T@D+D.T@dD))/n**3
    grid = arr([[1,-1],[1,2],[2,1]])
    cw = arr([Q(4,9),Q(1,9),Q(1,9)])
    weights = np.kron(np.kron(cw,cw),cw)
    X,L,P = [],[],[]
    for p,q,u in product(grid,repeat=3):
        x,y,w = sq(lift(p)),sq(lift(q)),B.T@u
        X.append(mom(x,y,sq(w))/n)
        L.extend(mom(x,y,cross(w,v))/n for v in D)
        P.append(mom(x,y,D.T@D)/n)
    assert (arr(X).T@weights==R0).all()
    columns = arr(X+L).T
    idx = pivots(columns)
    assert len(idx)==57
    base = columns[:,idx]
    # Build a quotient chart. Last six columns represent only the extra coordinates.
    U = [I(2)[0],I(2)[1],arr([Q(1),Q(1)])]
    dirs = [(k,u) for k in range(2) for u in U]
    mixed4 = [np.r_[u,v] for u,v in product(U[1:],repeat=2)]
    V = [np.r_[u,0*u] if k==0 else np.r_[0*u,u] for k,u in dirs]+mixed4
    simple = [pure(k,u,Q(0)) for k,u in dirs]
    extra = [pure(k,u,Q(1))-col for (k,u),col in zip(dirs,simple)]
    basis = np.column_stack((base,arr(simple+[mixed(v) for v in mixed4]+extra).T))
    rows = pivots(basis.T)
    assert len(rows)==73
    left = inv(basis[rows])

    def S(y):
        return sum(c*sq(v) for c,v in zip((left@y[rows])[57:67],V))

    # S(Id) is C/2 in the new coordinates.
    kappa = 1/(2*np.trace(inv(S(tangent))@S(Id)))
    assert kappa>0
    R1 = tangent-kappa*Id
    S1 = S(R1)
    reserve = sum(sq(v) for v in V)
    lam = 1/(2*np.trace(inv(S1)@reserve))
    assert lam>0
    d0,W = factor(S1-lam*reserve)
    mixed8 = [mixed(v) for v in mixed4+W]
    mass = arr([lam]*4+d0)
    remain = R1-arr(mixed8).T@mass
    slopes = (left@remain[rows])[67:]/lam
    centers = [Q((s+Q(1,2)).floor()) for s in slopes]
    both = [pure(k,u,s+sign) for (k,u),s in zip(dirs,centers) for sign in (-1,1)]
    extra20 = arr(both+mixed8).T
    v0 = arr([lam*(1+sign*(s-c))/2 for s,c in zip(slopes,centers)
              for sign in (-1,1)]+mass.tolist())
    full = np.column_stack((base,extra20))
    x0 = (left@(R1-extra20@v0)[rows])[:57]
    first = np.r_[x0,v0]
    assert (full@first==R1).all()

    def unpack(coeffs):
        out = arr([Q(0)]*81)
        out[idx] = coeffs[:57]
        return out[:27],out[27:].reshape(27,2),coeffs[57:]

    _,y0,_ = unpack(first)
    gamma = Q(2+max((v@v)/w for v,w in zip(y0,weights)).ceil())
    T = inv(full[rows,:73])
    for k in count(1):
        t = Q(1,2**k)
        K = 2-kappa*t
        if K<=0:
            continue
        R = K*Id-trial(t)
        target = (R-R0)/t-t*gamma*sum(P)
        coeffs = first.copy()
        coeffs[:73] += T@(target-R1)[rows]
        a0,y,v = unpack(coeffs)
        if min(v)<=0 or any(gamma*(c+t*a)<=u@u for c,a,u in zip(weights,a0,y)):
            continue
        # Verify every moment by forming the actual positive last-site matrices.
        total = t*(extra20@v)
        for (p,q,u),c,h0,r in zip(product(grid,repeat=3),weights,a0,y):
            w = B.T@u
            last = ((c+t*h0)*sq(w)+t*cross(w,D.T@r)+t*t*gamma*(D.T@D))/n
            total += mom(sq(lift(p)),sq(lift(q)),last)
        assert (total==R).all()
        assert 0<K<2
        return k,1/(2*K)


if __name__=='__main__':
    for value in sys.argv[1:] or ['21/10','3','4']:
        k,probability = construct(Q(value))
        print('m =',value,'t = 2^-'+str(k),'p =',probability)
