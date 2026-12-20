"""Integer lower-bound certificate for arbitrary-angle two-qubit designs.

Run with Python 3. No dependencies. The three excluded words are treated
analytically. The code never assumes a numerical optimizer is correct.
"""
from itertools import combinations
from fractions import Fraction

EDGES = tuple(combinations(range(6), 2))
SINGLES = tuple((i,) for i in range(6))
ACTIVE = {
    ((0,1), (0,2), (3,4), (3,5)),
    ((0,1), (0,2), (0,3), (1,4), (1,5)),
    ((0,1), (2,3), (0,2), (0,4), (2,5)),
}

def rename(word):
    """Relabel vertices in order of first appearance."""
    labels = {}
    out = []
    for a, b in word:
        i = labels.setdefault(a, len(labels))
        j = labels.setdefault(b, len(labels))
        out.append((min(i,j), max(i,j)))
    return tuple(out)

def neighbors(w):
    yield rename(w[::-1])
    for t, (a,b) in enumerate(w):
        swap = {a:b, b:a}
        suffix = tuple((swap.get(i,i), swap.get(j,j)) for i,j in w[t+1:])
        yield rename(w[:t+1] + suffix)
        if t and a not in w[t-1] and b not in w[t-1]:
            yield rename(w[:t-1] + (w[t], w[t-1]) + w[t+1:])

def cover(todo):
    """Every discarded word reaches the representative or an adjacent repeat.
    We need only that each move preserves the attainable moments.
    """
    remaining = todo.copy()
    while remaining:
        w = remaining.pop()
        stack, seen, repeat = [w], {w}, False
        while stack:
            v = stack.pop()
            if any(a == b for a,b in zip(v, v[1:])):
                repeat = True
                break
            for u in neighbors(v):
                if u not in seen:
                    stack.append(u)
                    seen.add(u)
        remaining.difference_update(seen)
        if not repeat:
            yield min(seen)

def support(labels, w):
    # At each gate, include both staying put and following the transposition.
    rows = {x:{x} for x in labels}
    for a,b in w:
        for x in labels:
            if a in x and b not in x:
                y = tuple(sorted((set(x) - {a}) | {b}))
                rows[x] = rows[y] = rows[x] | rows[y]
    return [(x,y) for x in labels for y in labels if y in rows[x]]

def equations(w):
    A = support(SINGLES, w)
    B = support(EDGES, w)
    slots = A+B
    # Constraints are lists of (variable, coefficient) with a right hand side.
    eq = []
    for direction in (0,1):
        for x in SINGLES+EDGES:
            eq.append(([(i,1) for i,pair in enumerate(slots)
                        if pair[direction] == x], 1))
        for v in range(6):
            for edge in EDGES:
                terms = [(i,-1) for i,pair in enumerate(A)
                         if pair[direction] == (v,) and pair[1-direction][0] in edge]
                terms += [(i,1) for i,pair in enumerate(B,len(A))
                          if v in pair[direction] and pair[1-direction] == edge]
                if terms:
                    eq.append((terms,0))
    # 187 divided by each primal weight (187/500 for A and 1 for B).
    return eq, [500]*len(A)+[187]*len(B)

def certify(w):
    # If Xz=b, h=X^T l, and d_j are the primal weights, then
    # 1+sum d_j z_j^2 >= 1+2 b^T l - sum h_j^2 / d_j.
    # Store h and l multiplied by D. Each step improves one multiplier.
    D = 10**6
    eq, q = equations(w)
    rows = [(terms, b, sum(q[i] for i,s in terms)) for terms,b in eq]
    h = [0]*len(q)
    linear = 0
    scale = 187*D**2
    # Upper threshold 61/16 + (5-k)*5/4 + (14-k)*3/32.
    threshold = 122 + (5-len(w))*40 + (14-len(w))*3
    for sweep in range(1,2001):
        for terms,b,den in rows:
            residual = 187*D*b - sum(s*h[i]*q[i] for i,s in terms)
            change = (residual + den//2)//den
            linear += b*change
            for i,s in terms:
                h[i] += s*change
        value = scale + 374*D*linear - sum(a*a*c for a,c in zip(h,q))
        gap = 32*value - threshold*scale
        if gap > 0:
            return sweep, Fraction(gap,32*scale)
    raise ArithmeticError(w)

def main():
    words = {()}
    found = set()
    for k in range(7):
        if k:
            words = {rename(w+(e,)) for w in words for e in EDGES
                     if not w or w[-1] != e}
        reps = set(cover(words))
        found.update(reps & ACTIVE)
        checks = [certify(w) for w in sorted(reps-ACTIVE)]
        print(k, len(words), len(reps), len(checks), max(x for x,y in checks),
              min(y for x,y in checks), flush=True)
    if found != ACTIVE:
        raise ArithmeticError(found)
    print('PASS')

if __name__ == '__main__':
    main()
