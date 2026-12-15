"""Small finite checks of the balanced and biased cube arguments.
This is not used for the asymptotic proofs. Python 3.10+, NumPy.
"""
from fractions import Fraction as F
from math import comb, prod, factorial, sqrt, cosh, acosh
from itertools import product, combinations
from functools import reduce
import numpy as np
if not __debug__:
    raise RuntimeError("Run without -O.")


def check_squares():
    for m in range(1,16):
        for L in [5,7,11,41,103]:
            nodes=[0,1]+[1+L*i*i for i in range(1,m+1)]
            w=[F(1,prod(abs(x-y) for y in nodes if y!=x)) for x in nodes]
            w=[z/sum(w) for z in w]
            assert all(x%2==i%2 for i,x in enumerate(nodes))
            assert all(sum((-1)**x*v*x**k for x,v in zip(nodes,w))==0
                       for k in range(m+1))
            A=prod(1+F(1,L*i*i) for i in range(1,m+1))
            assert A==w[1]/w[0]
            for i in range(1,m+1):
                assert w[i+1]/w[0] == (2*A*factorial(m)**2/
                    ((1+L*i*i)*factorial(m-i)*factorial(m+i)))
            # Verify the Gram zeros for all forbidden distances.
            n=nodes[-1]+5
            for b in range(m+1):
                assert sum((-1)**x*v*sum(F((-2)**j*comb(b,j)*comb(x,j),
                           comb(n,j)) for j in range(b+1)) for x,v in zip(nodes,w))==0


def check_balanced():
    for n in range(2,8):
        M=2**n
        A=np.zeros((M,M))
        for i in range(n):
            A[np.arange(M),np.arange(M)^(2**i)]=1/n
        idx=np.arange(M)
        wt=np.array([int(i).bit_count() for i in idx])
        B=(n*A+np.eye(M))/(n-1)
        tominus,t=np.zeros_like(B),np.eye(M)
        for ell in range(n):
            w=t[::-1,:]
            D=cosh(ell*acosh((n+1)/(n-1)))
            assert np.allclose(w.sum(0),D)
            assert np.linalg.eigvalsh(w).min()>=-1-1e-10
            assert np.max(abs(w.diagonal()))<1e-10
            for d in [2,3,4]:
                R=(n*(d+1)/2+1)/(n-1)
                target=((R+sqrt(1+R**2))**ell+(R-sqrt(1+R**2))**ell)/2
                cost=np.sum(np.abs(w)*d**wt[idx[:,None]&idx[None,:]])/M
                assert cost <= target*(1+1e-11)
            tominus,t=t, (1 if ell==0 else 2)*B@t-tominus


def check_discrete():
    for n in range(2,18):
        K=F(0)
        prior=[]
        for m in range(n):
            def falling(x,r):
                return prod(x-i for i in range(r))
            def p(j):
                return sum((-1)**(m-i)*comb(m,i)*falling(j+i-1,m)*
                           falling(j+i-1-n,m) for i in range(m+1))
            row=[p(j) for j in range(1,n+1)]
            norm=sum(x*x for x in row)
            assert norm==factorial(2*m)*factorial(m)**2*comb(n+m,2*m+1)
            assert all(sum(x*y for x,y in zip(row,q))==0 for q in prior)
            assert p(0)==(-1)**m*factorial(m)*factorial(n+m)//factorial(n)
            prior.append(row)
            K+=F(p(0)**2,norm)
            assert K==prod(F(n+1+i,n-i) for i in range(m+1))-1


def check_bias():
    for h in range(1,7):
        for g in [F(1,h+1),F(1,h+2),F(1,2*h+2)]:
            r=g/(1-g); a=g**h/(1-g**h)
            def q(j):
                return -a*sum((-1/r)**i*prod(F(j-k,i-k) for k in range(1,h+1)
                        if k!=i) for i in range(1,h+1))
            assert q(0)==1
            for j in range(1,45):
                assert (-r)**j*q(j)>=-a
    for r in [F(1,3),F(2,3),F(3,4)]:
        for h in [1,2,3,4]:
            def D(J):
                return sum(r**(-i)*prod(F(k,abs(k-i)) for k in J if i!=k) for i in J)
            J=min((J for J in combinations(range(1,32),h)
                      if all((i-s)%2==0 for s,i in enumerate(J,1))),key=D)
            Q=lambda j:sum((-1)**(i+1)*r**(-i)*prod(F(j-k,i-k)
                       for k in J if i!=k) for i in J)
            assert Q(0)==D(J)
            assert all((-r)**j*Q(j)>=-1 for j in range(1,100))
    for n in [2,3,5]:
        for g in [.2,1/3,.49,.5]:
            r=g/(1-g)
            K=reduce(np.kron,[np.array([[1-r,r],[1.,0.]])]*n)
            p=reduce(np.kron,[np.array([1-g,g])]*n)
            assert np.allclose(K.sum(1),1)
            assert np.allclose(p[:,None]*K,(p[:,None]*K).T)
            assert np.allclose(np.sort(np.linalg.eigvals(K).real),
                    np.sort([(-r)**j for j in range(n+1) for _ in range(comb(n,j))]))


def check_modes():
    for n in [3,4,6,8]:
        for r in [1,2,n-1]:
            V=np.fft.fft(np.eye(n),norm="ortho")[:,:r]
            for gamma in [.25,.5]:
                s2=s4=et=0.
                for pattern in product([0,1],repeat=n):
                    wt=sum(pattern);p=gamma**wt*(1-gamma)**(n-wt)
                    R=np.array(pattern)[:,None]*V
                    G=R.conj().T@R
                    vals=np.linalg.eigvalsh(G)
                    u,x,vh=np.linalg.svd(R,full_matrices=False)
                    J=(u@vh).conj().T
                    assert np.allclose(J@R,(vh.conj().T*x)@vh)
                    s2+=p*sum((vals-gamma)**2)
                    s4+=p*sum((vals-gamma)**4)
                    et+=p*sum(x)
                assert np.isclose(s2,gamma*(1-gamma)*r*r/n)
                assert s4<=3*r**3/n**2+1e-12
                assert et>=r*sqrt(gamma)-s2/(2*gamma**1.5)-1e-12


if __name__=="__main__":
    for test in [check_squares,check_balanced,check_discrete,check_bias,check_modes]:
        test()
        print(test.__name__, "PASS",flush=True)
