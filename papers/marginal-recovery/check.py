"""Finite checks for one-way quantum recovery. Run with NumPy.

Rounded examples, the resolvent coefficients and the two-point laws
are verified with integers and rationals. Matrix spot checks use floats.
"""
from fractions import Fraction as Q
from math import isqrt, comb, sqrt
from itertools import product, combinations
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
S = 10**42

def radical(x):
    x = Q(x)
    k = isqrt(S*S*x.numerator//x.denominator)
    return Q(k,S), Q(k+1,S)

def rounded(terms, expected):
    lo=hi=0
    for p,x in terms:
        a,b=radical(x)
        assert p>=0
        lo+=a*p
        hi+=b*p
    tol=Q(1,2*10**len(expected.split('.')[1]))
    assert Q(expected)-tol<lo**2<=hi**2<Q(expected)+tol
    return (lo+hi)**2/4

def subset_sums(w):
    for pick in product((0,1),repeat=len(w)):
        yield sum(pick),sum(x*y for x,y in zip(pick,w))

def examples():
    tables=[
       (Q(1,2),'666667 863471 956548 982681 991820 996006'),
       (Q(1),'500000 728553 895581 962824 983379 991959'),
       (Q(2),'333333 542846 764842 910498 965088 983684'),
       (Q(4),'200000 354510 568458 784455 917344 966013')]
    for s,row in tables:
        a=1/(1+s)
        for L,out in zip((1,2,4,8,16,32),row.split()):
            terms=((comb(L,k)*a**k*(1-a)**(L-k), k/(a*L))
                   for k in range(L+1))
            rounded(terms,'.'+out)

    def flatten(w,n):
        w=sorted(w,reverse=True)+[Q(0)]*n
        for k in range(n):
            a=sum(w[k:])/(n-k)
            if w[k]<=a:
                u=w[:k]+[a]*(n-k)
                assert sum(u)==1
                assert all(sum(u[:j])>=sum(w[:j]) for j in range(n+1))
                return u
        raise AssertionError

    def twice(w):
        return [x*y for x in w for y in w]
    p=[Q(3,5),Q(1,5),Q(1,5)]
    q=[Q(1,2)]*2
    scores=[]
    for w,num in zip([p,q,twice(p),twice(q)],
                     ['.97712362','.97140452','.99979793','1.00000000']):
        u=flatten(w,3)
        scores.append(rounded(((Q(1,3),Q(3,2)*(1-x)) for x in u),num))
    assert scores[0]>scores[1] and scores[2]<scores[3]
    p=[Q(32,50),Q(9,50),Q(9,50)]
    assert sum(x*x for x in p)==Q('.4744')
    a=Q(100,101)
    scores=[]
    for w,num in zip([p,q,twice(p),twice(q)],
                     ['.99822124','.99823670','.99931216','.99928080']):
        terms=((a**k*(1-a)**(len(w)-k),t/a) for k,t in subset_sums(w))
        scores.append(rounded(terms,num))
    assert scores[0]<scores[1] and scores[2]>scores[3]
    print('Rounded guarantees and both reversals verified.')

def edges():
    # Store sqrt(prod_{i in S} s_i) a_S by expanding its integrand.
    for L in range(1,7):
        U=set(range(L))
        s=[Q(i+1,i+3) for i in range(L)]
        w=[Q(2*i+3,13) for i in range(L)]
        lam=Q(5,17)
        subsets=[frozenset(t) for k in range(L+1) for t in combinations(U,k)]
        b={}
        for A in subsets:
            b[A]=0
            for B in subsets:
                q=1/(lam+sum(w[i]*(1+s[i]) for i in B))
                for i in U:
                    if i in A: q*=s[i]*(-1 if i in B else 1)/(1+s[i])
                    else: q*=(1 if i in B else s[i])/(1+s[i])
                b[A]+=q
            assert b[A]>0
        def edge(A,i):
            t=1-b[A|{i}]/b[A]
            assert 0<t<1
            return t
        for A in subsets:
            v=lam+sum(w[i]*edge(A,i) for i in U-A)
            for i in A:
                t=edge(A-{i},i)
                v-=w[i]*s[i]*t/(1-t)
            assert v==(0 if A else 1/b[A])
    print('All weighted edge cancellations through six factors verified.')

def matrices():
    rng=np.random.default_rng(118795)
    def normal(shape):
        return (rng.normal(size=shape)+1j*rng.normal(size=shape))/sqrt(2)
    def adj(x):
        return x.conj().T
    def close(x,y):
        np.testing.assert_allclose(x,y,rtol=1.e-11,atol=1.e-11)
    for n in range(2,8):
        for k in range(n):
            h=n-k
            ins=list(combinations(range(n),k))
            outs=list(combinations(range(n),k+1))
            V=np.zeros((n,len(outs),len(ins)))
            for i,S0 in enumerate(ins):
                for j in set(range(n))-set(S0):
                    row=outs.index(tuple(sorted(S0+(j,))))
                    V[j,row,i]=(-1)**sum(x<j for x in S0)/sqrt(h)
            close(sum(adj(v)@v for v in V),np.eye(len(ins)))
            close(sum(v@adj(v) for v in V),np.eye(len(outs))*(k+1)/h)
            for L in (1,2,3,n+1):
                M=normal((L,n))
                T=np.einsum('ai,ijk->ajk',M,V).reshape(-1,len(ins))
                t=np.linalg.eigvalsh(adj(M)@M)
                pred=sorted(sum(t[i] for i in A)/h for A in combinations(range(n),h))
                close(np.linalg.eigvalsh(adj(T)@T),pred)
    for _ in range(24):
        L,d=4,4
        w=rng.uniform(.1,.6,L)
        s=rng.uniform(.1,2,L)
        a=1/(1+s)
        # Two spectral values at random independent eigenbases.
        U=[np.linalg.qr(normal((d,d)))[0] for i in range(L)]
        Y=[[U[i]@np.diag((1+s[i])*np.eye(d)[j])@adj(U[i]) for j in range(d)] for i in range(L)]
        # Use independent Bernoulli masks on two-dimensional complementary subspaces.
        mats=[]
        for i in range(L):
            P=sum(Y[i][:2])
            Q0=sum(Y[i][2:])
            mats.append([(a[i]**(j+k)*(1-a[i])**(2-j-k),j*P+k*Q0)
                        for j,k in product(range(2),repeat=2)])
        ER=np.zeros((d,d),complex)
        for choices in product(*mats):
            p=np.prod([r[0] for r in choices])
            T=sum(w[i]*r[1] for i,r in enumerate(choices))
            ER+=p*np.linalg.inv(.47*np.eye(d)+T)
        ref=sum(np.prod([a[i] if k else 1-a[i] for i,k in enumerate(z)])/
                (.47+sum(w[i]*k/a[i] for i,k in enumerate(z)))
                for z in product(range(2),repeat=L))
        assert np.linalg.eigvalsh(ER).max()<=ref+1.e-12
    print('Exterior matrices and noncommuting resolvent samples passed.')

if __name__=='__main__':
    examples()
    edges()
    matrices()
