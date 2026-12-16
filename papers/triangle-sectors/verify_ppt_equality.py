"""Certificates for perfect sector readout on triangles with a GHZ resource.

Uses exact arithmetic and the Python 3.10+ standard library.
Checks all entries in the four blocks, including completeness of
the auxiliary outcome. No optimizer or numerical tolerances are needed.
"""

from itertools import combinations_with_replacement, product
from fractions import Fraction as Fr
from collections import defaultdict
from math import comb, lcm
from pathlib import Path
import lzma
import json

import sys


def configure(case_id):
    # M is the table size. Case 8 combines two blocks of size 4.
    global CASE, M, N, D, DIM, NUM, DIV, INDICES, K, P
    CASE = case_id
    M = 4 if case_id == 8 else case_id
    NUM, DIV = {5: (2, 1), 8: (1, 2)}.get(case_id, (1, 1))
    N = 2**M
    D = N*N
    DIM = D + int(case_id <= 4)
    INDICES = [(u,a,b) for u in range(M+1) for a in range(u+1) for b in range(M-u+1)]
    K = len(INDICES)
    P = [int(a == u and b == 0) for u, a, b in INDICES]


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def polynomial(n, a):
    """Coefficients of (3-z)^a (1+z)^(n-a)."""
    p = [1]
    for j in range(n):
        c, d = (3, -1) if j < a else (1, 1)
        p = [c * x + d * y for x, y in zip(p + [0], [0] + p)]
    return p


def matrices(m, indices):
    transform_matrix = []
    sum_matrix = [[] for _ in range(m + 1)]
    for i, (u, a, b) in enumerate(indices):
        r, s = polynomial(u, a), polynomial(m - u, b)
        transform_matrix.append([
            (j, r[c] * s[e]) for j, (v, c, e) in enumerate(indices)
            if v == u and r[c] and s[e]
        ])
        sum_matrix[a + b].append((i, comb(a + b, a) * comb(m - a - b, u - a)))
    for i, row in enumerate(transform_matrix):
        v = [0] * len(indices)
        for j, a in row:
            for k, b in transform_matrix[j]:
                v[k] += a * b
        require(sum(a for j, a in row) == 2**m, "The transform does not preserve the identity")
        require(v[i] == 4**m and sum(map(abs, v)) == 4**m, "The transform is not involutive")
    for row in sum_matrix:
        require(sum(a for i, a in row) == 2**m, "Incorrect multiplicity sum")
        require(sum(a * int(indices[i][0] == indices[i][1] and indices[i][2] == 0) for i, a in row) == 1, "Missing ideal label")
    return transform_matrix, sum_matrix


def apply_matrix(table, matrix, stride):
    """Apply a matrix along one axis of the flattened table in X,Y,Z order."""
    output = []
    for start in range(0, len(table), K * stride):
        for row in matrix:
            for p in range(start, start + stride):
                output.append(sum(table[p + j * stride] * a for j, a in row))
    return output


def normalization(table, sum_matrix):
    # Contract from left to right.
    for stride in (K * K, K, 1):
        table = apply_matrix(table, sum_matrix, stride)
    require(len(table) == (M + 1)**3, "Incorrect size after summation")
    return table


def expand(data):
    den = data["den"]
    t, k = data["T"], data["K"]
    require(type(den) is int and den > 0, "Invalid denominator")
    require(all(type(x) is int for x in t + k), "Noninteger entry")
    indices_t = combinations_with_replacement(range(K), 3)
    indices_k = (
        (i, j, l) for i in range(K)
        for j, l in combinations_with_replacement(range(K), 2)
    )
    vt = dict(zip(indices_t, t, strict=True))
    vk = dict(zip(indices_k, k, strict=True))
    print("Denominator", den, "entries of T and K", len(vt), len(vk))
    T, C, Q = [], [], []
    for i, j, l in product(range(K), repeat=3):
        T.append(vt[tuple(sorted((i, j, l)))])
        C.append(vk[i, min(j, l), max(j, l)])
        Q.append(den * P[i] * P[j] * P[l])
    return den, T, C, Q


def check_tables(data):
    transform_matrix, sum_matrix = matrices(M, INDICES)
    print('Factor', NUM, '/', DIV)
    den, T, C, Q = expand(data)
    min_diag = min(DIM * t - p for t, p in zip(T, Q))
    require(min_diag >= 0, "T does not dominate P/d")
    print("Minimum numerator of d T - P", min_diag)
    blocks = {}
    for block, strides in (
        ("original", ()), ("A", (K, 1)), ("B", (K * K, K)), ("C", (K * K, 1))
    ):
        t, c, p = T, C, Q
        for stride in strides:
            t = apply_matrix(t, transform_matrix, stride)
            c = apply_matrix(c, transform_matrix, stride)
            if block == "A":
                p = apply_matrix(p, transform_matrix, stride)
        mass_scale = den * N**len(strides)
        t_aux = [mass_scale - x for x in normalization(t, sum_matrix)]
        c_aux = [(DIM * DIV - NUM) * mass_scale - DIV * x for x in normalization(c, sum_matrix)]
        minima = (min(t), min(c), min(t_aux), min(c_aux))
        require(min(minima) >= 0, "Positivity failed in " + block)
        print(block, "scaled minima of T, K, T_aux, K_aux", *minima)
        if CASE == 8:
            blocks[block] = (2*mass_scale, [2*u for u in t], [x+2*y for x,y in zip(t,c)], [2*z for z in p])
        if block == "A":
            margin = min(DIV * y - abs(DIV * z - NUM * x) for x, y, z in zip(t, c, p))
            aux_margin = min(y - NUM * x for x, y in zip(t_aux, c_aux))
            require(min(margin, aux_margin) >= 0, "Comparison failed at A")
            print("Minimum margins at A and for the remainder", margin, aux_margin)
    print("Tables verified for m =", M, "and factor", NUM, "/", DIV)
    if CASE == 8:
        check_eight(blocks, sum_matrix)





def check_eight(blocks, sum_matrix):
    """Average the square of the four-copy auxiliary and correct two faces."""
    require(M == 4 and (NUM, DIV) == (1, 2), "Incorrect auxiliary")
    ind8 = [(u,a,b) for u in range(9) for a in range(u+1) for b in range(9-u)]
    L, _ = matrices(8, ind8)
    lookup = {p:i for i,p in enumerate(ind8)}
    peak = [INDICES.index((y,y,4-y)) for y in range(5)]
    partitions = [[] for _ in ind8]
    for i,(u,a,b) in enumerate(INDICES):
        for j,(v,c,d) in enumerate(INDICES):
            total = lookup[u+v,a+c,b+d]
            weight = (comb(a+c,a)*comb(b+d,b)*comb(u+v-a-c,u-a)
                    *comb(8-u-v-b-d,4-u-b))
            partitions[total].append((i,j,weight))
    require(all(sum(v for i,j,v in p)==70 for p in partitions), "Invalid 4+4 partition")
    delta_path = Path(__file__).with_name("delta_8.json.xz")
    with lzma.open(delta_path, "rt", encoding="utf8") as f:
        parts = json.load(f)
    require(all(type(d) is int and d>0 for d,_ in parts), "Noninteger scale")
    den = lcm(*(d for d,_ in parts))
    delta = defaultdict(int)
    for d, rows in parts:
        for i,y,j,v in rows:
            require(all(type(x) is int for x in (i,y,j,v)), "Noninteger row")
            require(0<=i<len(ind8) and 0<=j<len(ind8) and 0<=y<=8, "Out of range")
            delta[i,y,j] += v*(den//d)
    weights = defaultdict(int)
    for (i,y,j),v in delta.items():
        u,a,b = ind8[i]
        w,c,e = ind8[j]
        require(c+e<8 and (a!=u or b!=0), "Correction to a fixed row")
        weights[a+b,c+e] += (v*comb(8,y)*comb(a+b,a)*comb(8-a-b,u-a)
                           *comb(c+e,c)*comb(8-c-e,w-c))
    require(not any(weights.values()), "Correction does not sum to zero")
    columns = [[] for _ in ind8]
    for j,row in enumerate(L):
        for i,w in row:
            columns[i].append((j,w))

    def transform(table, axis):
        r = defaultdict(int)
        for entry_key,v in table.items():
            for j,w in columns[entry_key[axis]]:
                k = entry_key[:axis]+(j,)+entry_key[axis+1:]
                r[k] += v*w
        return {k:v for k,v in r.items() if v}

    dx, dz = transform(delta,0), transform(delta,2)
    cross_term = transform(dx,2)

    def maxima(table):
        vals = defaultdict(int)
        for (i,y,j),v in table.items():
            key = (ind8[i][0], y, ind8[j][0])
            vals[key] = max(vals[key],abs(v))
        return sum(v*comb(8,x)*comb(8,y)*comb(8,z) for (x,y,z),v in vals.items())

    for letter,table,lim in (("X",dx,7),("Z",dz,80)):
        require(maxima(table)<=lim*den*65536, "Maximum correction exceeded at "+letter)
    print("Corrections on the face",len(delta),"and after changing the cut",len(cross_term))
    for block,(mass_scale,t,g,q) in blocks.items():
        # An index in the four-copy table describes an input word
        # and an announcement. Maximize before summing over announcements.
        hmax = defaultdict(int)
        at_risk = []
        for pos,(i,j,l) in enumerate(product(range(K),repeat=3)):
            weak = g[pos]+q[pos] < 4*t[pos] if block=="A" else g[pos]<2*t[pos]
            if weak:
                key = (INDICES[i][0], INDICES[j][0], INDICES[l][0])
                hmax[key] = max(hmax[key],t[pos])
                if sum(INDICES[j][1:])==4:
                    at_risk.append((i,INDICES[j][0],l))
        total = sum(v*comb(4,x)*comb(4,y)*comb(4,z) for (x,y,z),v in hmax.items())
        limit = {"original":6,"A":12,"B":18,"C":18}[block]
        require(total<=limit*mass_scale,"Excess in the at-risk rows of "+block)
        # Budget for averaging two copies over the positions.
        gt = normalization(g,sum_matrix)
        tt = normalization(t,sum_matrix)
        bounds = {}
        for j,l in product(range(5),repeat=2):
            vals = [(a*5+j)*5+l for a in range(5)]
            bounds[j,l] = max(gt[p] for p in vals)
            if ((block in ("A","B") and j==4) or
                    (block in ("A","C") and l==4)):
                require(all(tt[p]==mass_scale for p in vals), "Incomplete T on a face")
        ordinary = [1-Fr(31,40)**j*Fr(37,40)**(8-j) for j in range(9)]
        transposed = [1-Fr(17,20)**(8-j) for j in range(9)]
        require(min(ordinary)>=Fr(9,20) and min(transposed[:-1])>=Fr(3,20),
               "Insufficient filter margin")
        yv = transposed if block in ("A","B") else ordinary
        zv = transposed if block in ("A","C") else ordinary
        def divide(r):
            return [(i,r-i,comb(r,i)*comb(8-r,4-i))
                    for i in range(max(0,r-4),min(r,4)+1)]
        for j,l in product(range(9),repeat=2):
            aux = sum(a*b*bounds[i,k]*bounds[h,v]
                      for (i,h,a),(k,v,b) in product(divide(j),divide(l)))
            remainder = Fr(65536)-Fr(aux,(70*mass_scale)**2)
            vector_filter = yv[j]*zv[l]
            require(remainder>=18000*vector_filter+(2 if vector_filter else 0),
                   "Insufficient budget at "+block)
        if block not in ("A","B"):
            continue
        # Check the altered entries and the sums of two at-risk entries.
        # The product inequality covers all other entries.
        correction = delta if block=="A" else cross_term
        scale = den if block=="A" else 65536*den
        target = set(correction)
        def join_indices(i,j):
            return lookup[tuple(a+b for a,b in zip(INDICES[i],INDICES[j]))]
        for (i,y,j),(a,w,b) in product(at_risk,repeat=2):
            target.add((join_indices(i,a),y+w,join_indices(j,b)))
        for i,y,j in target:
            v = 0
            for a,b,c in divide(y):
                for l,r,w in partitions[i]:
                    for h,z,k in partitions[j]:
                        p1 = (l*K+peak[a])*K+h
                        p2 = (r*K+peak[b])*K+z
                        if block=="A":
                            val = g[p1]*g[p2]+q[p1]*q[p2]-2*t[p1]*t[p2]
                        else:
                            val = g[p1]*g[p2]-t[p1]*t[p2]
                        v += c*w*k*val
            require(v*scale + correction.get((i,y,j),0)*mass_scale**2*70**3>=0,
                   f"Face check failed for {block} at {(i,y,j)}")
        print("Special rows checked in",block,len(target))
    alpha = (Fr(3,2)*12**2/Fr(3,20)**2
            + 2*(Fr(3,4)*18**2+7)/(Fr(3,20)*Fr(9,20))
            + (Fr(3,4)*6**2+2*80)/Fr(9,20)**2)
    require(alpha<=18000,"Total exceeds the budget")
    print("Correction budget",alpha,"<= 18000")
    print("Certificate verified for m = 8 and d = 65536")



def verify_case(case_id):
    configure(case_id)
    prefix = "aux_" if case_id in (5, 8) else "ppt_"
    path = Path(__file__).with_name(f"{prefix}{M}.json.xz")
    print("Case", case_id, "file", path.name, flush=True)
    with lzma.open(path, "rt", encoding="utf8") as stream:
        check_tables(json.load(stream))
    if case_id != 8:
        print("Sufficient dimension", DIM, "for", case_id, "triangles", flush=True)


def main():
    # No arguments runs all cases. Case 9 needs both auxiliary tables.
    selected = [int(x) for x in sys.argv[1:]] or [1,2,3,4,5,8,9,6,7]
    require(all(1 <= i <= 9 for i in selected), "Choose cases 1 through 9")
    completed = set()
    for i in selected:
        for case_id in ((5, 8) if i == 9 else (i,)):
            if case_id not in completed:
                verify_case(case_id)
                completed.add(case_id)
        if i == 9:
            print("Factors 2 and 1/2 give sufficient dimension 262144 for m = 9")
    print("All requested checks completed")


if __name__ == "__main__":
    main()
