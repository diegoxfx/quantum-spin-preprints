"""Verify integer identities for the 32 exact maps and 256 diagonal effects."""
from itertools import product
from collections import Counter

def mul(a,b):
    return tuple(tuple(sum(a[i][m]*b[m][j] for m in range(2)) for j in range(2)) for i in range(2))

def transpose(a):
    return tuple(zip(*a))
def check():
    if not __debug__:
        raise RuntimeError("Use normal Python mode without -O")
    I=((1,0),(0,1))
    X=((0,1),(1,0))
    Z=((1,0),(0,-1))
    J=((0,1),(-1,0))
    answers=[]
    for t,u in product(range(2),repeat=2):
        T=Z if t else I
        U=X if u else I
        V=mul(T,U)
        for signs in product([-1,1],repeat=4):
            s=signs[0]*signs[1]*signs[2]*signs[3]
            if s!=-(-1)**(t*u):continue
            answers.append((t,u,signs))
            for a,b,c,d in product(range(2),repeat=4):
                amplitude=0
                for r,w in product(range(2),repeat=2):
                    amplitude+=V[r][a]*V[w][b]*(int(r==w and c==d)+s*V[r][d]*V[c][w])
                assert amplitude==J[a][c]*J[b][d]
    assert len(answers)==32
    hist=Counter()
    for bits in product([-1,1],repeat=8):
        count=0
        for t,u,signs in answers:
            if all(bits[2*i]*bits[2*i+1]**r==signs[i] for i,r in enumerate((t,u,t,u))):
                count+=1
        hist[count]+=1
    assert hist=={1:128,3:128}
    print("OK: 32 Bell identities, 128 cells at 1/3 and 128 cells at 1, p = 32/96.")
if __name__=="__main__":check()
