"""Exact integer/rational certificate of the remaining approximate-design bounds.
Place next to certify.py and run with Python 3.10 or later.
"""
from certify import EDGES, cover, rename, equations
from fractions import Fraction as F
from math import gcd

def subtract(row, factor, pivot, multiple):
    # Exact row operation factor*row - multiple*pivot, followed by
    # division by the gcd. The right hand side occupies index -1.
    result = {j:factor*x for j,x in row.items()}
    for j,x in pivot.items():
        value = result.get(j,0)-multiple*x
        if value:
            result[j] = value
        else:
            result.pop(j,None)
    d = gcd(*result.values())
    if d>1:
        result = {j:x//d for j,x in result.items()}
    return result

def dot(a,b):
    return sum(x*b.get(j,0) for j,x in a.items() if j>=0)

def certify(w, use_S, target):
    if target<=2+int(use_S):
        return
    rows, weights = equations(w)
    nA = 0 if use_S else weights.count(500)
    pivots, orthogonal = {}, []
    lower = F(1)
    for terms,rhs in rows:
        row = dict(terms)
        if rhs:
            row[-1] = rhs
        # If minimizing only C, remove A coordinates before projection.
        for j,pivot in pivots.items():
            if j in row:
                row = subtract(row,pivot[j],pivot,row[j])
        j = min((i for i in row if 0<=i<nA), default=None)
        if j is not None:
            pivots[j] = row
            continue
        # Orthogonalize equations, applying identical operations to rhs.
        for base,norm in orthogonal:
            inner = dot(row,base)
            if inner:
                row = subtract(row,norm,base,inner)
        norm = dot(row,row)
        if norm:
            lower += F(row.get(-1,0)**2,norm)
            if lower>=target:
                return
            orthogonal.append((row,norm))
        elif row:
            raise ArithmeticError('inconsistent constraints')
    raise ArithmeticError(w,use_S,target,lower)

def check_all():
    words = {()}
    for k in range(7):
        if k:
            words = {rename(w+(e,)) for w in words for e in EDGES
                     if not w or w[-1]!=e}
        reps = set(cover(words))
        for w in sorted(reps):
            certify(w,False,F(81,16)+max(F(5,4)*(4-k),F(27,16)*(4-k)))
            certify(w,True,10+max(F(39,16)*(3-k),3*(3-k)))
        print(k,len(reps),flush=True)

if __name__=='__main__':
    check_all()
    print('PASS')
