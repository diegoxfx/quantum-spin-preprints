"""Exact finite optimization for the two-Bell fidelity of a pure four-qubit state.

This reference implementation takes verified spectral data, never guesses Jordan
multiplicities. It uses only the Python standard library. Fraction inputs are
required for noninteger coordinates. Each record (p,q,m,k) gives d=p+i*q with
d^2 a distinct nonzero eigenvalue of X X^T, its algebraic multiplicity m, and
the largest Jordan block k. Use product_cut=True for product inputs in one of
AB|CD or AD|CB. More general algebraic inputs obey the same face algorithm.
"""
from fractions import Fraction as R
from itertools import combinations, product
from math import sqrt


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def unique_solution(rows):
    """Gauss-Jordan on a square augmented matrix with Fraction entries."""
    a = [list(r) for r in rows]
    n = len(a)
    for i in range(n):
        pivot = next((k for k in range(i,n) if a[k][i]),None)
        if pivot is None:
            return None
        a[i],a[pivot] = a[pivot],a[i]
        a[i] = [c/a[i][i] for c in a[i]]
        for k in range(n):
            if k != i:
                a[k] = [x-a[k][i]*y for x,y in zip(a[k],a[i])]
    return [line[-1] for line in a]


def validate(spectrum):
    if sum(m for _,_,m,_ in spectrum) > 4:
        raise ValueError("Total multiplicity exceeds four.")
    seen = set()
    rows = []
    for p,q,m,k in spectrum:
        if not isinstance(p,(int,R)) or not isinstance(q,(int,R)):
            raise TypeError("Supply integer or Fraction coordinates.")
        if not all(isinstance(x,int) for x in (m,k)) or not 1 <= k <= m <= 4:
            raise ValueError("Require integers 1 <= k <= m <= 4.")
        p,q = R(p),R(q)
        lam = p*p-q*q, 2*p*q
        if lam == (0,0) or lam in seen:
            raise ValueError("Record each distinct nonzero eigenvalue once.")
        seen.add(lam)
        rows.append((p,q,m,k))
    return rows


def optimal_fidelity(spectrum, *, product_cut=False):
    """Conditional fidelity supremum. Input consists of (Re d,Im d,m,k) records."""
    rows = validate(list(spectrum))
    if product_cut:
        return R(1,4)
    best = R(1,2)
    if not rows:
        return best
    b = sum(m*(p*p+q*q) for p,q,m,k in rows)
    p0,q0 = rows[0][:2]
    one_line = all(p*q0==q*p0 for p,q,_,_ in rows)
    for signs in product((-1,0,1),repeat=len(rows)):
        if not any(signs):
            continue
        form = [[R(b),R(0),R(0)], [R(0),R(b),R(0)], [R(0),R(0),R(-2)]]
        eq = [R(0),R(0),R(1)]
        half = [[R(0),R(0),R(1)]]
        for s,(p,q,m,k) in zip(signs,rows):
            if s == 0:
                half.extend(([p,-q,R(1)],[-p,q,R(1)]))
                continue
            a = [s*p,-s*q,R(-1)]
            half.append(a)
            eq = [x+k*y for x,y in zip(eq,a)]
            for i,x in enumerate([p,-q]):
                for j,y in enumerate([p,-q]):
                    form[i][j] -= 2*k*x*y
            form[2][2] += 2*k
        base = [eq]
        if one_line:
            base.append([q0,p0,R(0)])
        for count in range(4-len(base)):
            for subset in combinations(half,count):
                active = base+list(subset)
                n = len(active)
                kkt = [form[i]+[row[i] for row in active]+[R(0)] for i in range(3)]
                kkt += [row+[R(0)]*n+[R(j==0)] for j,row in enumerate(active)]
                sol = unique_solution(kkt)
                if sol is None:
                    continue
                z = sol[:3]
                if any(dot(row,z)<0 for row in half):
                    continue
                den = 2 + dot(z,[dot(row,z) for row in form])
                if den <= 0:
                    raise ArithmeticError("The normalization must be positive.")
                best = max(best,1/den)
    return best


def exceeds_half(spectrum):
    """Exact strict test independent of the face search."""
    rows = validate(list(spectrum))
    a = sum(k*(p*p-q*q) for p,q,m,k in rows)
    b = sum(k*2*p*q for p,q,m,k in rows)
    c = sum((m-k)*(p*p+q*q) for p,q,m,k in rows)
    return a*a+b*b > c*c


def cycle_fidelity(u, v):
    """Analytic answer for an ideal cycle. Inputs are cos(theta), tr(U)/2.

    This routine uses binary floats. An isolated value at v=1 is intentional.
    Do not round near-degenerate data to make it an exact classification.
    """
    if not (-1 <= u <= 1 and -1 <= v <= 1):
        raise ValueError("Use cosines between -1 and 1.")
    if u+v<0 or (u+v==0 and u<0):
        u,v=-u,-v
    a = sqrt((1+u)/2)
    c = sqrt((u+v)/2)
    b2 = (1-u)/2
    B = 1+u+v
    if u<=0 or v==1:
        return max(.5,b2/B)
    S = a+c
    if u>=2*c*S:
        return (1+u)/(2*B)
    return (2*S*S-u)/(4*(S*S-u))


if __name__ == '__main__':
    examples = [
        ([],R(1,2)),
        ([(1,0,1,1)],R(1)),
        ([(1,0,3,1)],R(1,2)),
        ([(1,0,3,3)],R(2,3)),
        ([(1,0,1,1),(R(1,2),0,2,1)],R(7,10)),
    ]
    for record,target in examples:
        ans=optimal_fidelity(record)
        if ans!=target or (ans>R(1,2))!=exceeds_half(record):
            raise AssertionError((record,ans,target))
        print(record,'->',ans)
    print("Product exception ->",optimal_fidelity([(1,0,4,1)],product_cut=True))
