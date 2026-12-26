"""Exact integer certificate for the nine-product channel. Python >= 3.9.
Rows of each 2x2 matrix are read from left to right, top row first.
"""
from fractions import Fraction as F
from itertools import combinations

TERMS = ('ph','pu','hp','zp','oh','oz','ho','uo','uu')
TURNS = ((0,-1),(1,1),(1,0),(1,-1),(0,0),(1,-1),(0,0),(0,-1),(-1,0))
EDGES = tuple(combinations(range(4),2))

def vector(g,s,t):
    a,b,c,d = {'u':(g,0,0,0),'p':(0,1,0,0),'o':(1,1,0,0),
               'h':(0,1,1,1),'z':(g,0,1,1)}[s]
    return a-t*c,b-t*d,c+t*a,d+t*b

def wedge(a,b):
    return [a[i]*b[j]-a[j]*b[i] for i,j in EDGES]

def matrix(g):
    ops = [(vector(g,s,t),vector(g,r,v))
           for (s,r),(t,v) in zip(TERMS,TURNS)]
    return [[x*y for x in wedge(a,c) for y in wedge(b,d)]
            for (a,b),(c,d) in combinations(ops,2)]

def determinant(rows):
    n=len(rows)
    prev=sign=1
    for h in range(n-1):
        k=next((k for k in range(h,n) if rows[k][h]),None)
        if k is None:
            return 0
        if k!=h:
            rows[k],rows[h]=rows[h],rows[k]
            sign=-sign
        pivot=rows[h][h]
        for i in range(h+1,n):
            x=rows[i][h]
            for j in range(h+1,n):
                val=pivot*rows[i][j]-x*rows[h][j]
                rows[i][j],rem=divmod(val,prev)
                assert rem==0
            rows[i][h]=0
        prev=pivot
    return sign*rows[-1][-1]

def polynomial(g):
    return 4096*g**40*(64*g**7+16*g**5-116*g**4-48*g**3-2*g**2+25*g+6)

def check():
    # Four factors linear in g per entry. Degree at most 36*4.
    for g in range(145):
        assert determinant(matrix(g)) == polynomial(g),g
    z=F(8,31)
    assert F(25,4)+6-116*z**4-48*z**3-2*z**2 > 0
    coord={'u':(1,0,0),'p':(0,1,0),'o':(0,0,1),'h':(0,1,1),'z':(1,0,1)}
    # Both sides have degree at most two in q.
    for q in (1,2,3):
        x=(1,q,q)
        lo=q*(q-1)//2
        weights=[lo+q,q,lo,q,lo,q,lo,q,1]
        for i in range(3):
            for j in range(3):
                assert sum(w*coord[a][i]*coord[b][j]
                           for (a,b),w in zip(TERMS,weights)) == x[i]*x[j]
    print('OK: determinant at 145 integers, sign on the interval, and weights.')
if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    check()
