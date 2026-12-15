"""Exact tests for Section 16. No external dependencies."""
from fractions import Fraction as F
from itertools import product
from math import prod

bits = tuple(product((0,1), repeat=4))
signs = tuple(product((-1,1), repeat=4))
even = tuple(b for b in bits if sum(b)%2==0)

def projection(X, s):
    a,b,c,d = X
    return tuple(F(j+s*k,2) for j,k in zip(X,(d,-c,-b,a)))

def det(X):
    a,b,c,d = X
    return a*d-b*c

def norm2(X):
    return F(sum(x*x for x in X),2)

def check_signs():
    for X in product(range(-2,3),repeat=4):
        if not det(X):
            continue
        s = 1 if det(X)>0 else -1
        U,V = projection(X,s),projection(X,-s)
        assert norm2(U)-norm2(V)==abs(det(X))
        assert sum(u*v for u,v in zip(U,V))==0
        assert norm2(U)==(norm2(X)+abs(det(X)))/2
    p=F(28,100)
    a=1/(2*p)-1
    assert 1-a==F(3,14) and 4-1/p==F(3,7)

def noise(t):
    total=answer=score=F()
    for b in even:
        orientation = tuple((-1)**v for v in b)
        # In cyclic order, edge bits correspond to AB, BC, CD, DA.
        e = (0, b[1], b[1]^b[2], b[0])
        assert all(e[i-1]^e[i]==b[i] for i in range(4))
        m0 = (e[0],e[0],e[2],e[2])
        for s in signs:
            parity = prod(s)
            psi = []
            for x in bits:
                A,B,C,D=x
                f0 = int(A==B and C==D)
                f1 = int(A==D and C==B)
                sign0 = (-1)**sum(a*v for a,v in zip(x,m0))
                sign1 = sign0*prod(orientation[i]**x[i] for i in range(4))
                z = sign0*f0 + parity*sign1*f1
                assert z==f0+parity*f1
                if parity<0:
                    assert z==(C-A)*(D-B)
                psi.append(z)
            physical=F(sum(z*z for z in psi),128)
            assert physical==F(2+parity,32)
            for u in signs:
                w=prod((1+t*a*c)/2 for a,c in zip(u,s))/8
                total+=w*physical
                if parity<0:
                    answer+=w*physical
                # Final projected cycle trace is parity, reference weight w/16.
                score+=w*parity/16
    assert total==1 and answer==F(1,4) and score==0

if __name__=="__main__":
    check_signs()
    for t in [F(1,7),F(1,2),F(7,8)]:
        noise(t)
    print("Exact phase estimates and eight sign tuples at three noise levels verified.")
