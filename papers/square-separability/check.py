"""Proof checks for square-separability.tex. Python 3, python-flint 0.9.0."""
from math import comb, log, prod
from itertools import permutations, product
from fractions import Fraction as Q
from flint import fmpq, fmpq_mat, arb, arb_mat, ctx

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
ctx.prec = 192

# 1. Dihedral orbits in the permutation algebra and pair decompositions.
identity = tuple(range(4))
group = tuple(permutations(identity))
dihedral = tuple(tuple((k + s*j) % 4 for j in identity)
                 for k in identity for s in (1, -1))


def compose(p, q):
    return tuple(p[i] for i in q)


def inverse(p):
    return tuple(p.index(i) for i in identity)


def orbit(p):
    return frozenset(compose(compose(g, p), inverse(g)) for g in dihedral)


def cycles(p):
    visited = set()
    n = 0
    for i in identity:
        if i not in visited:
            n += 1
            while i not in visited:
                visited.add(i)
                i = p[i]
    return n


def require(ok):
    if not ok:
        raise ArithmeticError("Certificate check failed")


def pair(name):
    a, b = map(int, name[:2])
    amplitudes = {(a, b): 1}
    if len(name) == 3:
        amplitudes[b, a] = {"+": 1, "-": -1}[name[2]]
    return amplitudes


def moment(o, names):
    x, y = map(pair, names)
    v = {s + t: a*b for s, a in x.items() for t, b in y.items()}
    return Q(sum(a*v.get(compose(s, p), 0)
                 for s, a in v.items() for p in o), sum(a*a for a in v.values()))


seeds = (("00", "01-"), ("00", "12-"), ("01", "01"), ("01", "02"),
            ("01-", "01-"), ("01-", "02-"), ("01-", "23-"), ("01+", "02+"))
weights = ((-70, 120,  60, -40,  0),
         (  0,   0,  60,   0,  0),
         ( 70,-120,  90, -20,  0),
         (  0,   0,-180, 120,  0),
         (-35,  50, -30,  10,  1),
         (  0,   0,  60,   0, -6),
         (  0,   0,   0,   0,  6),
         ( 70,  60,   0, -20,  0))
levels = (4, 2, 0, -2, -4)
orbits = sorted({orbit(p) for p in group}, key=min)
edges = orbits[1]


def apply_shift(v, e):

    return {p: sum(v.get(compose(g, p), 0) for g in edges) - e*v.get(p, 0)
            for p in group}


def projector(e):
    v = {identity: 1}
    for f in levels:
        if f != e:
            v = apply_shift(v, f)
    require(not any(apply_shift(v, e).values()))
    den = prod(e-f for f in levels if f != e)
    return {p: Q(a, den) for p, a in v.items()}


def evaluate(b, t):
    return sum(a*t**k for k, a in enumerate(b))


def check_pairs():
    require(len(orbits) == 8 and edges == orbit((1, 0, 2, 3)))
    spectrum = [projector(e) for e in levels]
    a = [[sum(v[p]*4**cycles(compose(g, p)) for g in o for p in group)
          for v in spectrum] for o in orbits]
    require(a[0] == [35, 110, 60, 50, 1])
    for o, row in zip(orbits, a):
        m = [moment(o, s) for s in seeds]
        require(row == [sum(x*b for x, b in zip(m, col)) for col in zip(*weights)])

    L, R = Q(3, 2), Q(11, 5)
    for b in weights[:-1]:
        for k in range(5):
            ck = sum(x*comb(i, j)*L**(i-j)*R**j*comb(4-i, k-j)
                     for i, x in enumerate(b) for j in range(min(i, k)+1))
            require(ck >= 0)
    require(evaluate(weights[-1], 2) > 0 > evaluate(weights[-1], R))

    w = [compose(g, h) for g in edges
         for h in (identity, (2, 1, 0, 3), (0, 3, 2, 1), (2, 3, 0, 1))]
    require(sorted(w) == sorted(orbits[1] | orbits[2] | orbits[6]))
    require([sum(a[j][i] for j in (1, 2, 6)) for i in range(5)] == [560, 0, 0, -160, 0])
    require(L**3 < Q(7, 2) < (Q(8, 5))**3)
    require(evaluate(a[1], Q(8, 5)) > 0 > evaluate(a[1], 2))

    print("Permutation traces and pair weights verified.")


# 2. Full separability. The entries of each linear system are interval balls.
def as_int(x):
    require(x.denominator == 1)
    return int(x)


def coefficients():
    projectors = [projector(e) for e in levels]
    return [[as_int(sum(v[p]*4**cycles(compose(g, p)) for g in o for p in group))
             for v in projectors] for o in orbits]


A = coefficients()


def parameters(t):
    D, E, C, F, G, H, K, L = (sum(a*t**i for i, a in enumerate(row)) for row in A)
    J = G-H
    B = E+K-2*J
    require(J > 0 and B+C > 0 and B-C > 0)
    p = ((F-2*L-E+2*J)*(B+C)-C*C+2*B*B)/(B-C)
    q = E-p
    require(p > 0 and q > 0)
    u, v, h = -C/p, B/p-1, 1-2*J/q
    s, d = p*p/(B+C), q*q/(4*J)
    z = (G+H-(B+C)/4)/J
    R = L-s*v*v-d*h*h
    require(0 < u < 1 and v > 0 and u*u > 4*v)
    require(0 < h < 1 and 0 < z < 1 and D > s+d)
    return R, u, v, h


def witness(u, v, h):
    m = 1-u+v

    M = arb_mat([[m, -u*m, u*u-2*v, 0, v*v],
                 [-1, u-m, 2*u, 0, 0],
                 [1, -u, -2, 0, 2*v],
                 [2*(1-h), 0, 2*h, -(1-h)**2, h*h],
                 [-2, 0, 2, 2*(1-h), 2*h]])
    r = arb_mat([[-v*m], [v], [-(m+v)], [2*h*(1-h)], [2-4*h]])
    sol = M.solve(r)
    a, b, f, e, g = [sol[i, 0] for i in range(5)]
    require(all(w > 0 for w in [a, b, f, e, g]))
    require(4*(b+f)*(1+g) > (b+1)**2 and 2+g-e > 0)
    c = [0, a, b, f, -e, e, 1, g]
    pol = [sum(y*m for y, m in zip(c, col)) for col in zip(*A)]
    t = arb("1.545 +/- 0.056")
    require(sum(i*pol[i]*t**(i-1) for i in range(1, 5)) < 0)
    print("Witness (a,b,f,e,g)", *(float(x) for x in [a, b, f, e, g]))
    return c


def simple(x, y):
    u, v = x+y, x*y
    m = 1-u+v
    return [1, m, -m*u, u*u-2*v, m*m/8, m*m/8, m*v, v*v]


def double(h):
    z = 1-h
    return [1, 2*z, 0, 2*h, z*z/2, -z*z/2, -2*h*z, h*h]


def warm_side(t):

    base = [[as_int(moment(o, sem)) for o in orbits]
            for sem in [("00", "12"), ("00", "01"), ("01", "23")]]
    base.extend([simple(-arb(2)/3, -arb(2)/3), simple(0, arb(2)/3),
                 simple(arb(1)/3, 1), double(arb(0)), double(arb(2)/3)])
    M = arb_mat(base).transpose()
    B = arb_mat([[sum(z*comb(i, j)*comb(4-i, k-j)*t**j
                      for i, z in enumerate(row) for j in range(min(i, k)+1))
                  for k in range(4)] for row in A])
    sol = M.solve(B)
    require(all(sol[i, k] > 0 for i in range(8) for k in range(4)))


def bridge():

    for o in orbits:
        m = [moment(o, s) for s in seeds]
        require(moment(o, ("00", "11")) == m[0]-2*m[3]+m[5]+m[7])
    t = arb("1.495 +/- 0.0051")
    b = [sum(y*t**i for i, y in enumerate(row)) for row in weights]
    for j in [0, 5, 7]:
        b[j] += b[3]/2

    require(list(weights[3]) == [0, 0, -180, 120, 0])
    require(all(y > 0 for j, y in enumerate(b) if j != 3))


def check_boundary():
    ctx.prec = 192
    left = Q("1.49011872158462")
    right = Q("1.49011872158464")
    require(parameters(left)[0] > 0 > parameters(right)[0])
    t = arb("1.49011872158463 +/- 1.1e-14")
    require(arb("0.19942789784951") < t.log()/2 < arb("0.19942789784953"))
    _, u, v, h = parameters(t)
    witness(u, v, h)
    warm_side(t)
    bridge()
    print("Boundary decomposition and witness verified.")
    print("x* in", t.log()/2)


# 3. Pure products for fixed partitions, block masses and filters.
# In 'single' the first site is |0>. Strings in 'pairs' encode two local factors.
single=[
'101 -110', '101','201','102 -120 201',
'021 -102 -120 210','021 -102 -201 -210','021 -102 120 210',
'021 -120 -201','112 -121 211','231 312 -321',
'132 -213 -231 -312 -321','132 213 312 321']

last='-2*01 03 -11 13 -2*21 2*23 -30 -2*31 33'
pairs=[('23','20'),('03','-23 32'),('00','11'),('12 20','13 -30'),
     ('-03 30','22'),('-02 03','21 23'),('11 12','-12 21'),
     ('02 33','02 11'),('-01 10','22 32'),('02 21','13 30'),(last,last)]

def vector(s,k):
    v={}
    for word in s.split():
        coeff,idx=word.split('*') if '*' in word else ('-1' if word[0]=='-' else '1',word.lstrip('-'))
        assert len(idx)==k and set(idx)<=set('0123')
        h=tuple(int(x) for x in idx)
        assert h not in v
        v[h]=int(coeff)
    return v
def cut_orbits(k):
    sides=[set(range(k)),set(range(k,4))]
    sub=[g for g in dihedral if set(g[:k]) in sides]
    def orb(p):
        return frozenset(compose(compose(g,v),inverse(g)) for g in sub for v in [p,inverse(p)])
    return sorted(set(orb(p) for p in group),key=min)
def partition(k):
    O=cut_orbits(k)
    cols=[('0',w) for w in single] if k==1 else pairs
    assert len(cols)==len(O)
    M=[]
    for a,b in cols:
        v={x+y:r*s for x,r in vector(a,k).items() for y,s in vector(b,4-k).items()}
        d=sum(x*x for x in v.values())
        M.append([fmpq(sum(z*v.get(compose(w,p),0) for w,z in v.items() for p in o),
                        len(o)*d) for o in O])
    A=fmpq_mat(M).transpose()
    assert A.det()!=0
    Y=[[sum(v[p]*4**cycles(compose(min(o),p)) for p in group)
         for o in O] for v in [projector(j) for j in levels]]
    Y=fmpq_mat([[int(x) for x in u] for u in Y]).transpose()
    assert all(sum(projector(j)[p]*4**cycles(compose(min(o),p)) for p in group)==
               Q(int(Y[i,l])) for l,j in enumerate(levels) for i,o in enumerate(O))
    coef=A.solve(Y)
    assert A*coef==Y
    positive_coeffs(coef.tolist(),149,152,100)
    print("Cut size",k,"product columns",len(cols),"with positive weights")
    return coef.tolist()

def positive_coeffs(rows,l,r,den):

    for row in rows:
        n=len(row)-1
        out=[sum(a*den**(n-j)*sum(comb(j,h)*r**h*l**(j-h)*comb(n-j,p-h)
                      for h in range(min(j,p)+1)) for j,a in enumerate(row))
             for p in range(n+1)]
        assert min(out)>0,(row,out)

def sectors():

    l=(2,1,0,3);r=(0,3,2,1);D=(1,0,3,2)
    expected={(1,1):([35,0,45,20,0],[35,0,-45,20,0]),
              (-1,-1):([0,20,15,0,1],[0,20,-15,0,1]),
              (-1,1):([0,45,0,15,0],[0,0,0,0,0]),
              (1,-1):([0,45,0,15,0],[0,0,0,0,0])}
    for a,b in expected:
        blk={tuple(range(4)):1,l:a,r:b,compose(l,r):a*b}
        def tr(q):
            return [sum(y*sg*4**cycles(compose(compose(g,h),q))/4
                        for g,y in projector(e).items() for h,sg in blk.items()) for e in levels]
        assert (tr(tuple(range(4))),tr(D))==expected[a,b]

def check_weights():

    P=(35,0,45,20,0);D=(35,110,60,50,1)
    L=(35,0,-45,20,0)
    A=(Q(35,2),0,Q(15,2),-10,0)
    W=(0,45,0,15,0);E=(0,90,0,-30,0)
    M=(0,20,15,0,1);F=(0,20,-15,0,1);G=(0,0,0,0,6)

    assert tuple(Q(x*e-y,6) for x,y,e in zip(P,L,levels))==A
    rest=lambda X,Y:[x-y for x,y in zip(X,Y)]
    prod=lambda c,X:[c*x for x in X]
    positive_coeffs([W,E,rest(prod(2,W),E),M,F,G,rest(rest(M,F),G),
                 L,rest(rest(P,L),prod(3,A))],149,152,100)
    z=Q(1,22)
    eta=(150*z-1579*z*z)/6
    tr=1579*(1+2*z)*(2+z/2)-543*5*z/2
    assert eta>0 and tr>0 and 3*tr<12582*(1+2*z)

    pmax=Q(3029,2000)
    val=lambda poly,t:sum(q*t**i for i,q in enumerate(poly))
    assert val(A,Q(149,100))>0>val(A,pmax)

    spent=prod(-12582*(1+2*z)/(3*eta),A)
    res=rest(rest(P,L),prod(-tr/eta,A))
    positive_coeffs([rest(D,spent),res],2980,3029,2000)

    from flint import arb,ctx
    ctx.prec=180
    l=arb('1.51373119219923');u=arb('1.51373119219924')
    pol=lambda t:4*t**3-3*t*t-7
    assert pol(l)<0<pol(u)
    top=(arb(3029)/2000).log()/2
    assert top-u.log()/2>arb('0.00025')
    # Relative to the warmer temperature, the width equals 1 - x_P / x_B.
    width=100*(1-l.union(u).log()/(2*top))
    assert arb('0.12232')<width<arb('0.12233')
    print("Relative temperature width in percent",width.str(10))
    print("Certified endpoint",top.str(19),"minimum width", (top-u.log()/2).str(16))
    print("Attempt probability at endpoint",float(val(spent,pmax)/val(D,pmax)))
    print("Residual SS weight",float(val(res,pmax)/val(D,pmax)))

def filters():


    z=Q(1,22)
    pairA=[(0,0),(0,2),(0,3)]
    pairB=[(0,1),(1,2),(1,3)]
    aa=[Q(1),z,z];bb=[z/2,Q(1),Q(1)]
    assert not set(pairA).intersection(pairB)


    def matrix_element(a,b):
        n=0
        for p,q in product(set((a,a[::-1])),set((b,b[::-1]))):
            for k in range(2):
                if p[1-k]==q[1-k]:n+=1
        return Q(n*n,(1+(a[0]!=a[1]))*(1+(b[0]!=b[1])))
    C=[[matrix_element(a,b)*aa[i]*bb[j] for j,b in enumerate(pairB)] for i,a in enumerate(pairA)]
    assert C==[[z,0,0],[z*z/2,z,0],[z*z/2,0,z]]
    assert all(sorted((0,u))==list(a) and sorted((1,u))==list(b) for u,a,b in zip([0,2,3],pairA,pairB))
    assert 1579*sum(map(sum,C))-543*9*z==1579*z**2-150*z
    assert sum(a*b for a,b in zip(aa,bb))==5*z/2


# 4. Integer partial-transpose certificates. The sites here are indexed 0,...,3.
base = tuple(product(range(4), repeat=4))
index = {x: i for i, x in enumerate(base)}


def pt_matrix(coef, cut):

    M = {}
    for p, a in coef.items():
        require(a == int(a))
        a = int(a)
        for x in base:
            y = compose(x, p)
            u = tuple(y[i] if i in cut else x[i] for i in range(4))
            v = tuple(x[i] if i in cut else y[i] for i in range(4))
            ij = (index[u], index[v])
            M[ij] = M.get(ij, 0) + a
    require(all(M.get((j, i), 0) == a for (i, j), a in M.items()))
    return {ij: a for ij, a in M.items() if a}


def multiply(A, B):
    rows = [[] for _ in base]
    for (j, k), b in B.items():
        rows[j].append((k, b))
    C = {}
    for (i, j), a in A.items():
        for k, b in rows[j]:
            C[i, k] = C.get((i, k), 0) + a*b
    return {ij: c for ij, c in C.items() if c}


def scale(A, s):
    return {ij: a*s for ij, a in A.items() if a*s}


def combine(matrices, weights):
    S = {}
    for M, c in zip(matrices, weights):
        for ij, a in M.items():
            S[ij] = S.get(ij, 0)+c*a
    return S


def positive(M):

    neighbors = [set() for _ in base]
    for (i, j), a in M.items():
        if a:
            neighbors[i].add(j)
    remaining = set(range(len(base)))
    while remaining:
        block = [remaining.pop()]
        for i in block:
            new = neighbors[i] & remaining
            block.extend(new)
            remaining -= new
        B = [[M.get((i, j), 0) for j in block] for i in block]
        den = 1
        for k in range(len(B)):
            pivot = B[k][k]
            require(pivot > 0)
            for i in range(k+1, len(B)):
                for j in range(k+1, len(B)):
                    B[i][j], remainder = divmod(pivot*B[i][j]-B[i][k]*B[k][j], den)
                    require(remainder == 0)
            den = pivot


def check_pt():
    T = [{p: 24*a for p, a in projector(e).items()} for e in levels]
    test = {p: a for o, a in zip(orbits, (0, 1, 1, 0, -1, -1, 1, 0))
            for p in o if a}
    alternating = (0, 2)
    R = pt_matrix(test, alternating)
    require(multiply(R, R) == scale(R, 24))
    require(sum(R.get((i, i), 0) for i in range(len(base))) == 360)
    pol = [28, 0, 12, -16, 0]
    for cut in [(0,), (0, 1), alternating]:
        P = [pt_matrix(coef, cut) for coef in T]
        if cut == alternating:
            for i, B in enumerate(P):
                require(multiply(B, R) == scale(R, pol[i]))
                P[i] = combine([B, R], [24, (24 if i == 0 else 0)-pol[i]])
        for k in range(5):

            weights = [sum(comb(i, j)*comb(4-i, k-j)*25**(4-j)*38**j
                         for j in range(min(i, k)+1)) for i in range(5)]
            positive(combine(P, weights))
        print("Five positive coefficients for cut", cut)
    f = lambda t: 28+12*t*t-16*t**3
    a, b = Q(1), Q(38, 25)
    require(f(a) > 0 > f(b))
    for _ in range(80):
        t = (a+b)/2
        if f(t) > 0:
            a = t
        else:
            b = t
    print("PPT threshold, approximate x", log(float(b))/2)


if __name__ == "__main__":
    check_pairs()
    check_boundary()
    partition(1)
    partition(2)
    sectors()
    filters()
    check_weights()
    check_pt()
    print("All certificates passed.")
