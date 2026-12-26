"""Separable completion for the full interval 3 <= m <= 4.

Assume the three exact parameters are within 10^-30 of predict.txt and
the central success block has the indicated double eigenvalue K.
Uses the Taylor enclosures from taylor.py and only integer comparisons.
"""
from flint import fmpz_mat
import taylor as tm
from taylor import TM, S, zero, one
from fractions import Fraction as Fr
from pathlib import Path
from math import isqrt
from itertools import combinations, product

HERE = Path(__file__).resolve().parent
Q = 10**24
assert S == 10**90 and tm.N >= 54

def preconditioner(H):
    """Approximate right inverse B/Q. Correctness is checked independently."""
    n = len(H)
    A = fmpz_mat([[v.p[0]*Q//S for v in row] for row in H])
    At = A.transpose()
    M = [[int(v)//Q for v in row]+[Q*int(i==j) for j in range(n)]
         for i,row in enumerate((A*At).tolist())]
    for i in range(n):
        p = max(range(i,n),key=lambda j:abs(M[j][i]))
        M[i],M[p] = M[p],M[i]
        tail = [x*Q//M[i][i] for x in M[i][i+1:]]
        for j in range(n):
            if j!=i:
                M[j][i+1:] = [x-M[j][i]*u//Q for x,u in zip(M[j][i+1:],tail)]
        M[i][i+1:] = tail
    B = At*fmpz_mat([r[n:] for r in M])
    return fmpz_mat([[int(x)//Q for x in r] for r in B.tolist()])

def norm(M):
    return 1+isqrt(sum(v*v for v in M.entries()))

def certify(H,target):
    n = len(H)
    B = preconditioner(H)
    # Bound ||I-H B/Q||_F, scaled by S Q. Keep signed coefficients
    # up to degree 3, then majorize the tail entry by entry.
    err = 0
    D = 4
    for k in range(D):
        A = fmpz_mat([[(v.p[k] if len(v.p)>k else 0) for v in row] for row in H])
        prod = A*B
        if k==0:
            for i in range(n):
                prod[i,i] -= S*Q
        err += norm(prod)
    tail = fmpz_mat([[v.r+sum(map(abs,v.p[D:])) for v in row] for row in H])
    err += norm(tail*fmpz_mat([[abs(v) for v in r] for r in B.tolist()]))
    residual = 1+isqrt(sum((t-sum(row[:120],zero)).mag()**2 for t,row in zip(target,H)))
    largest = 1+isqrt(max(sum(v*v for v in r) for r in B.tolist()))
    # The exact correction B (H B)^(-1) residual has infinity norm
    # bounded by largest * residual / (S Q - err).
    assert 10*(err+residual*largest) < 9*S*Q
    return Fr(err,S*Q), Fr(residual*largest,S*Q-err)

def gauss(A,Y):
    n = len(A)
    M = [r+s for r,s in zip(A,Y)]
    for i in range(n):
        p = max(range(i,n),key=lambda j:M[j][i].mag())
        M[i],M[p] = M[p],M[i]
        inv = M[i][i].inv()
        tail = [x*inv for x in M[i][i+1:]]
        for j in range(n):
            if j!=i:
                M[j][i+1:] = [x-M[j][i]*u for x,u in zip(M[j][i+1:],tail)]
        M[i][i+1:] = tail
    return [row[n:] for row in M]
def weight(t):
    i,j,k = t
    return (k==0)-(i==0), (k==2)-(j==0)


def key(t,u):
    return tuple(tuple(sorted(pair)) for pair in zip(t,u))


def verify(c,s,a,b,K,rays):
    ell = tm.frac('1.03')
    m, n = (a+one/a)/tm.frac(2), (a-one/a)/tm.frac(2)
    # U^t U in coordinates h=(1,0), f=(0,1).
    G = [[m+c*n,s*n],[s*n,m-c*n]]
    A = [(one/ell,-b/ell),(zero,one),(one,zero)]
    C = [((c-b*s)/ell,(s+b*c)/ell),(-s,c),(c,s)]
    D = [(ell,zero),(b,one),(ell*c,ell*s),(-s-b*c,c-b*s)]
    def gram(F,L):
        return [[sum((x[i]*L[i][j]*y[j] for i,j in product(range(2),repeat=2)),zero)
                 for y in F] for x in F]
    grams = gram(A,G), gram(C,G), gram(D,[[one,zero],[zero,one]])
    triples = list(product(range(3),range(3),range(4)))
    central = [t for t in triples if weight(t)==(0,0)]
    keys = sorted({key(t,u) for t in triples for u in triples if weight(t)==weight(u)})
    assert len(central)==12 and len(keys)==116
    def moment(F,k):
        ((i,j),(p,q),(u,v)) = k
        return F[0][i][j]*F[1][p][q]*F[2][u][v]
    target = [(K if all(i==j for i,j in k) else zero)-moment(grams,k) for k in keys]
    loc = {k:i for i,k in enumerate(keys)}
    pos = [[loc[key(t,u)] for u in central] for t in central]
    # If the central residual has nullity >=2, the invertible minor
    # below makes these its exact kernel vectors, normalized at P.
    P = [1,5]
    J = [j for j in range(12) if j not in P]
    V = [[zero,zero] for _ in central]
    V[1], V[5] = [one,zero], [zero,one]
    Z = gauss([[target[pos[i][j]] for j in J] for i in J],
              [[-target[pos[i][j]] for j in P] for i in J])
    for j,row in zip(J,Z):
        V[j] = row
    # This consistency test does not replace the double-eigenvalue hypothesis.
    for i,p in product(range(12),range(2)):
        r = sum((target[pos[i][j]]*V[j][p] for j in range(12)),zero)
        assert r.l <= 0 <= r.h
    # Matrix T of 23 selected constraints (central residual times V).
    T = []
    for i,p in product(range(12),range(2)):
        if (i,p)==(1,1):
            continue
        row = [zero]*116
        for j in range(12):
            h = pos[i][j]
            row[h] = row[h]+V[j][p]
        T.append(row)
    F = []

    # Each ray is predicted by ten degree-nine polynomials. D is the
    # Jacobian of its two kernel constraints. We correct a pair of
    # coordinates in a single factor, so the constraints are affine
    # in that pair and one two-by-two solve is exact.
    for i in range(0,len(rays),10):
        row = rays[i:i+10]
        D = [[zero]*10 for p in range(2)]
        for j,(x,y,w) in enumerate(central):
            u,v,t = x,y+3,w+6
            for a1,a2,a3 in [(u,v,t),(v,t,u),(t,u,v)]:
                coeff = row[a2]*row[a3]
                for p in range(2):
                    D[p][a1] += V[j][p]*coeff
        pairs = [pair for r in (range(3),range(3,6),range(6,10)) for pair in combinations(r,2)]
        a,b = D
        dets = [a[u]*b[v]-b[u]*a[v] for u,v in pairs]
        k = max(range(len(pairs)),key=lambda j:abs(dets[j].p[0]))
        u,v = pairs[k]
        s0,s1 = sum(a[j]*row[j] for j in range(3)),sum(b[j]*row[j] for j in range(3))
        inv = dets[k].inv()
        row[u] -= (s0*b[v]-s1*a[v])*inv
        row[v] -= (s1*a[u]-s0*b[u])*inv
        rank_one = [[[p*q for q in v] for p in v] for v in (row[:3],row[3:6],row[6:])]
        F.append([moment(rank_one,k) for k in keys])
    assert len(F)==120 and len(T)==23
    # H=[F,T^t]. Since T F = 0 and T target = 0, the component of
    # any exact solution contributed by T^t is zero by orthogonality.
    return certify(list(zip(*(F+T))),target)

def read(name,scale):
    return [TM([int(x)*(S//scale) for x in r.split()]) for r in (HERE/name).read_text().splitlines()]

def part(i,n=16):
    root = read('predict.txt',10**90)
    curves = read('curves.txt',10**11)
    assert len(root)==3 and all(len(v.p)==55 for v in root)
    assert len(curves)==1200 and all(len(v.p)==10 for v in curves)
    # On this closed subinterval z=2m-7=t+h*u with -1<=u<=1.
    h = Fr(1,n)
    t = (2*i+1)*h-1
    def sub(x):
        u = x.restrict(t,h)
        return TM(u.p[:11],u.r+sum(map(abs,u.p[11:])))
    a,b,K = [sub(x).pad(S//10**30) for x in root]
    rays = [sub(x) for x in curves]
    m = (7+tm.frac(t)+tm.frac(h)*tm.z)/2

    old = tm.N
    try:
        tm.N = 10
        c,s = (m*m-1)/(m*m+1),2*m/(m*m+1)
        return verify(c,s,a,b,K,rays)
    finally:
        tm.N = old

if __name__ == "__main__":
    for j in range(16):
        d,e = part(j)
        print("Part",j+1,"of 16. Upper bounds in thousandths for defect and weight correction:",
              -((-1000*d)//1), -((-1000*e)//1), flush=True)
