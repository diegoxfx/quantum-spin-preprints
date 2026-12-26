"""Exact coefficient and positivity checks. No floating-point optimization."""
from bernstein import *

UNIT=10**14
MARGIN=UNIT//10**7

def check_positive(A):
    """Successive leading minors by fraction-free symmetric elimination."""
    previous=1
    while A:
        pivot=A[0][0]
        assert pivot>0
        W=[]
        for i in range(1,len(A)):
            w=[]
            for j in range(1,len(A)):
                q,r=divmod(A[i][j]*pivot-A[i][0]*A[0][j],previous)
                assert r==0
                w.append(q)
            W.append(w)
        previous,A=pivot,W

def gram(lines):
    B=basis(2)+basis(1)
    assert list(map(len,B))==[14,12,12,11,5,5,5,4]
    approx=defaultdict(int)
    for k,b in enumerate(B):
        n=len(b)
        v=list(map(int,next(lines).split()))
        assert len(v)==n*(n+1)//2
        A=[[0]*n for _ in range(n)]
        for (i,j),a in zip(cwr(range(n),2),v):
            A[i][j]=A[j][i]=a-int(i==j)*MARGIN
            e=mono(b[i],b[j])
            w=a*(1+(i!=j))
            approx[e]+=w
            if k>=4:
                for r in range(3):
                    t=mono(e,mono(atom(r),atom(r)))
                    approx[t]-=w
        check_positive(A)
    assert all(sum(e[:3])+sum(e[4:])>=2 for e in approx)
    return approx

def verify():
    F=polynomial()
    assert S%UNIT==0
    lines=iter((DIR/'squares.txt').read_text().splitlines())
    worst=0
    for k in range(32):
        tables,remainder=controls(F,k,32,7)
        for C in tables:
            A=gram(lines)
            err=sum(abs(C.get(e,0)-A.get(e,0)*(S//UNIT))for e in set(A)|set(C))
            worst=max(worst,err+remainder)
    assert next(lines,None) is None
    assert 10**10*worst<S and MARGIN*10**7==UNIT
    print('Maximum total coefficient error less than',1+worst*10**14//S,'times 10^-14.')
    print('All 256 certificates checked with Gram margin 10^-7.')

if __name__=='__main__':verify()
