"""Exact certificate for the four-point agreement theorem, 1/2 <= r <= 11/20.

Run with Python 3.10 or later. Only standard-library integer and rational
arithmetic is used. No numerical solvers, input files or network calls.
All coordinates are scaled so the target radius is one and T=1/r.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, lcm


def weights(t):
    d, h = 2-t, t-1
    m = Q(19,110)+d*Q(1,20)
    q = d*Q(3,484)
    a = 1-(3*t+1)*d*m-2*q
    b = t*h+h*d*m
    c = d*((t+3)*m-1)*Q(1,2)+2*q
    e = d*h*m
    return [12*t*t*h*(2*t-1), 6*t*t*h, a, -2*a, b, -b, c, -6*c,
            2*d*t*h, -e, e, -2*q, 12*q]


# o=1, a=z, A=conjugate z, b=z^2, B=conjugate(z)^2, q=|z|^2.
words = "oooo ooAa ooBb ooqq oAAb oAaq oBqb oqqq AAaa AAqb ABab BBbb qqqq".split()
orbits = [sorted(set(permutations(w)) | set(permutations(w.swapcase()
    .replace("O","o").replace("Q","q")))) for w in words]
degrees = dict(o=0,a=1,A=1,b=2,B=2,q=2)
powers = dict(o=0,a=1,A=-1,b=2,B=-2,q=0)


def norm(t):
    return 24*t*(t-1)*(t+1)**2


def check_diameter():
    # Degree <=4 in T. Compare coefficients of all powers of four scalars.
    for t in range(5):
        C = defaultdict(Q)
        for val, orb in zip(weights(t),orbits):
            for x in orb:
                C[tuple(degrees[z] for z in x)] += val
        for k in product(range(3),repeat=4):
            value = 0
            if sum(k)==0:
                value = 12*t*t*(t-1)*(2*t-1)
            elif max(k)==1 and sum(k)==2:
                value = 12*t*t*(t-1)
            elif k==(1,1,1,1):
                value = 12*t*(t-1)*(2-t)
            assert C[k]==value
        assert sum(C.values())==norm(t)


def gram_is_psd(M):
    # Exact symmetric elimination. A zero pivot must have zero row.
    A = [[Q(z) for z in row] for row in M]
    while A:
        p = A[0][0]
        assert p>=0
        if p==0:
            assert not any(A[0])
            A = [row[1:] for row in A[1:]]
        else:
            A = [[row[j]-row[0]*A[0][j]/p for j in range(1,len(A))]
                 for row in A[1:]]


# Each block uses k sites. Unused sites give factors 1-a_i^2-b_i^2.
# Entries 0,1,2 denote longitudinal coordinates. 3,4,5 are transverse.
BLOCKS = [
    (1,[(3,)]),
    (2,[(3,4)]),
    (2,[(4,),(3,)]),
    (2,[(0,4),(3,1)]),
    (3,[(4,5),(3,5),(3,4)]),
    (3,[(5,),(4,),(0,1,5),(0,4,2),(3,),(3,1,2),(3,4,5)]),
    (3,[(0,4,5),(3,1,5),(3,4,2)]),
    (3,[(1,5),(4,2),(0,5),(0,4),(3,2),(3,1)])]

def orbit_key(monomial):
    return tuple(sorted((monomial.count(i),monomial.count(i+3)) for i in range(3)))


def gram_poly(entry):
    # Map to sums of coefficients over permutation orbits. This corresponds
    # to averaging each squared expression over all six permutations.
    denominator, rows = entry
    P = defaultdict(Q)
    assert len(rows)==len(BLOCKS)
    for (k,basis),items in zip(BLOCKS,rows):
        order = len(basis)
        A = [[0]*order for _ in range(order)]
        assert len(items)==order*(order+1)//2
        it = iter(items)
        for i in range(order):
            for j in range(i+1):
                A[i][j]=A[j][i]=next(it)
        gram_is_psd(A)
        for i,m in enumerate(basis):
            for j,n in enumerate(basis):
                for ex in product((0,1,2), repeat=3-k):
                    factors = [k+l+3*(e-1) for l,e in enumerate(ex) if e]
                    idx = orbit_key(list(m+n)+2*factors)
                    P[idx] += Q(A[i][j]*(-1)**len(factors),denominator)
    return P


def negative_quadratic(t):
    # Minus 1/4 of the coefficient of z_1^2 for z_1 real.
    # Expand the other three z_i = a_i + i b_i in the actual orbit sum.
    # Each entry is (power of a, power of b, coefficient after removing i^b).
    D = {"o":[(0,0,1)], "a":[(1,0,1),(0,1,1)], "A":[(1,0,1),(0,1,-1)],
         "b":[(2,0,1),(1,1,2),(0,2,1)], "B":[(2,0,1),(1,1,-2),(0,2,1)],
         "q":[(2,0,1),(0,2,-1)]}
    R = defaultdict(Q)
    for val,orb in zip(weights(t),orbits):
        for a,b,c,d in orb:
            if degrees[a]!=2:
                continue
            for x,y,z in product(D[b],D[c],D[d]):
                e = x[1]+y[1]+z[1]
                if e%2:
                    continue  # conjugation symmetry
                idx = tuple(sorted((x[:2],y[:2],z[:2])))
                R[idx] -= Q(val*x[2]*y[2]*z[2]*(-1)**(e//2),4)
    return R


def check_concavity():
    # Bernstein basis of degree three in h=(2-T)*11/2.
    # H_0=(b_1+b_2+b_3)^2. H_1 through H_3 use the stored Gram matrices.
    P0 = defaultdict(Q)
    for i,j in product(range(3,6),repeat=2):
        P0[orbit_key([i,j])] += 1
    G = [P0]+[gram_poly(z) for z in GRAMS]
    for h in [Q(j,3) for j in range(4)]:
        H = negative_quadratic(2-Q(2,11)*h)
        for key in set(H).union(*G):
            assert H[key] == sum(comb(3,j)*h**j*(1-h)**(3-j)*P[key]
                                  for j,P in enumerate(G)), (key,h)
GRAMS=[(1331000000, [[822484], [48622613], [42699958, 41923783, 42701142], [14199108, 13376217, 14199108], [3807473, 648780, 3807991, 646866, 646866, 3807991], [1203724842, 1202991405, 1203725787, 6925831, 6926469, 6192108, 6925193, 6925193, 5459355, 6191812, 1202992406, 1202992406, 6925193, 6925193, 1203725787, 6925193, 6925193, 5458431, 5458431, 6925193, 6191812, 20293757, 20293757, 1848500, 1846097, 20293757, 1846097, 44800129], [25125287, 1611841, 25125287, 1611841, 1611841, 25125287], [774642, 41261, 774642, 41261, 41261, 774642, 41261, 41261, 41261, 774642, 41261, 41261, 41261, 41261, 774642, 41261, 41261, 41261, 41261, 41261, 774642]]), (1331000000, [[590816], [77254937], [78146045, 77557127, 78147003], [25581820, 24800875, 25581820], [9873027, 462158, 9873358, 464519, 464519, 9873358], [1084106488, 1083515153, 1084104824, 13104239, 13104783, 10856228, 13103695, 13103695, 10266207, 10858298, 1083513860, 1083513860, 13103695, 13103695, 1084104824, 13103695, 13103695, 10267334, 10267334, 13103695, 10858298, 38421977, 38421977, 3656757, 3658919, 38421977, 3658919, 70664121], [42412315, 2608760, 42412315, 2608760, 2608760, 42412315], [851840, 166375, 851840, -70543, -70543, 851840, -70543, -70543, -214291, 851840, -70543, -214291, 166375, -70543, 851840, -214291, -70543, -70543, 166375, -70543, 851840]]), (1331000000, [[0], [95630133], [108000000, 108000000, 108000000], [36000000, 36000000, 36000000], [16125061, 105146, 16122403, 105149, 105149, 16122403], [972000000, 972000000, 972000000, 18000000, 18000000, 15000000, 18000000, 18000000, 15000000, 15000000, 972000000, 972000000, 18000000, 18000000, 972000000, 18000000, 18000000, 15000000, 15000000, 18000000, 15000000, 53894852, 53894852, 5382342, 5382342, 53894852, 5382342, 86630133], [55876711, 3617658, 55876711, 3617658, 3617658, 55876711], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]])]


def conv(x,y):
    s = [0]*(len(x)+len(y)-1)
    for i,v in enumerate(x):
        for j,z in enumerate(y):
            s[i+j] += v*z
    return s


def angle_basis():
    # z=(1+i p)/(1-i p). In z^k, clearing with (1+p^2)^2 gives
    # (1+i p)^(2+k) (1-i p)^(2-k). Omit i^degree until multiplying.
    D={}
    for a,k in powers.items():
        D[a]=conv([comb(2+k,i) for i in range(3+k)],
                  [(-1)**i*comb(2-k,i) for i in range(3-k)])
    items = []
    for j,orb in enumerate(orbits):
        for a,b,c,d in orb:
            items.append((j,degrees[a],D[b],D[c],D[d]))
    return items


def evaluate(t,terminal,basis):
    co=weights(t)
    A=defaultdict(Q)
    for j,s,x,y,z in basis:
        mult=co[j] if terminal else co[j]*t**s
        if terminal:
            # Additional factor (T-1)+(T+1)p^2 per angle.
            # The omitted i^2 contributes a minus sign here.
            x,y,z=(conv(v,[t-1,0,-t-1]) for v in (x,y,z))
        m=len(x)
        for i,d in enumerate(x):
            if not d:continue
            for k,e in enumerate(y):
                if not e:continue
                for l in range((i+k)%2,m,2):
                    if z[l]:
                        A[i,k,l]+=mult*d*e*z[l]*(-1)**((i+k+l)//2)
    if terminal:
        for i,j,k in product(range(4),repeat=3):
            A[2*i,2*j,2*k]-=norm(t)*(t-1)**3*comb(3,i)*comb(3,j)*comb(3,k)
    return {k:v for k,v in A.items() if v}


def homogeneous(terminal):
    # Lagrange interpolation at integers 0,...,d. Multiply by (1+b)^d
    # after substituting T=(2+(20/11)b)/(1+b). No rounding is used.
    d=7 if terminal else 6
    basis=angle_basis()
    result=[defaultdict(Q) for _ in range(d+1)]
    for i in range(d+1):
        L=[Q(1)]
        for j in range(d+1):
            if i!=j:
                L=conv(L,[Q(2-j,i-j),(Q(20,11)-j)/(i-j)])
        for k,y in evaluate(i,terminal,basis).items():
            for j,v in enumerate(L):
                result[j][k]+=y*v
    ret=[]
    for h in result:
        den=lcm(*(v.denominator for v in h.values()))
        ret.append({k:int(v*den) for k,v in h.items() if v})
    return ret


def positive_cube(P,d,signs,inverse):
    cur={}
    for k,c in P.items():
        a,b,e=[d-k[j] if inverse[j] else k[j] for j in range(3)]
        cur[a+b+e,b+e,e]=c*signs[0]**k[1]*signs[1]**k[2]
    for j,degree in enumerate((3*d,2*d,d)):
        out=defaultdict(int)
        for k,c in cur.items():
            for h in range(degree-k[j]+1):
                key=k[:j]+(k[j]+h,)+k[j+1:]
                out[key]+=c*comb(degree-k[j],h)
        cur=out
    return cur


def check_angles(terminal):
    # Permutation symmetry allows sorting the three reduced magnitudes
    # in decreasing order. Simultaneous sign reversal fixes sign one.
    d=6 if terminal else 4
    cells=count=0
    for P in homogeneous(terminal):
        for k,c in P.items():
            assert max(k)<=d and sum(k)%2==0
            assert all(P.get(p,0)==c for p in permutations(k))
        for signs in product((-1,1),repeat=2):
            for inverse in product((False,True),repeat=3):
                V=positive_cube(P,d,signs,inverse)
                assert min(V.values(),default=0)>=0
                count+=sum(v>0 for v in V.values())
                cells+=1
    print("Terminal" if terminal else "Exterior",cells,"arrays,",count,"positive coefficients")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_diameter()
    check_concavity()
    print("Diameter polynomial, all Gram identities and positive semidefiniteness: passed")
    check_angles(False)
    check_angles(True)
    print("All rational and integer checks passed.")
