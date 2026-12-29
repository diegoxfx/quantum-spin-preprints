"""Exact checks for the one-column estimates (Python 3 and SymPy)."""
from itertools import product
import sympy as s


def zero(x):
    return s.simplify(s.expand(x)) == 0


def matrix_zero(X):
    return all(zero(z) for z in s.SparseMatrix(X).todok().values())


def polynomial_checks():
    d, r, t = s.symbols("d r t", positive=True)
    g = (d-(d-1)*r)*(d-(d+1)*t/r)
    assert zero(g.subs(t, (d-1)*r**2/(d+1)) - (d-(d-1)*r)**2)
    assert zero(g.subs(r, 1)-(d-(d+1)*t))
    assert zero((r+t)**2-(t-r-2)**2-4*(r+1)*(t-1))
    assert zero((d-(d-1)*r)**2-(2*r**2-((d+1)*r**2-d))
                - d*(d-1)*(1-r)**2)
    assert zero((r-t)**2-(1-t)*(r*r-t)-t*(r-1)**2)
    L=d-(d-1)*r
    c=2*r*r-L*L
    assert zero((2*r-L)**2-c-2*(L-r)**2)
    assert zero((2*r-L)**2+c-2*r*(3*r-2*L))
    for n in (2, 3, 4, 5, 11, 100):
        b=s.Rational(n,n+2)
        assert zero((s.sqrt(n**2+b)-n*s.sqrt(b))**2-b)
        r0=2*s.Rational(n,2*n+1)
        assert zero(c.subs({d:n,r:r0})+r0**2/4)
        h=n/(n-1+s.sqrt(2))
        assert zero(c.subs({d:n,r:h}))


def block(P, X, Q):
    return P.row_join(X).col_join(X.H.row_join(Q))


def graph(U):
    I=s.eye(U.rows)
    return block(I,U,I)


def tensor(A, B):
    return s.kronecker_product(s.SparseMatrix(A), s.SparseMatrix(B))


def identity_protocol(d):
    I=s.eye(d)
    e=I[:,0]
    p=s.sqrt(d)/(1+s.sqrt(d))
    mean=s.zeros(d)
    for k in range(d):
        w=I[:,k]
        W=w*w.T
        P=p*I+d*(1-p)*W
        mean+=P/d
        J=I.copy()
        J.row_swap(0,k)
        assert J*e==w
        for sigma in (-1,1):
            U=sigma*J.T
            avg=s.zeros(2*d)
            for h in (-1,1):
                V=sigma*w*e.T+h*(J-w*e.T)
                assert V.H*V==I and U*V*e==e
                avg+=graph(V)/2
            rem=block(d*(1-p)*W,-p*sigma*w*e.T,(1-p)*I)
            assert zero(d*(1-p)**2-p**2)
            assert matrix_zero(block(P,s.zeros(d),I)-p*avg-rem)
    assert matrix_zero(mean-I)


def fixed_pair(d, ell):
    I=s.eye(d)
    e=I[:,0]
    L=d-(d-1)*ell
    p=ell**2
    # These cases have p=ell^2, below the other constraint.
    assert s.simplify(d*(1-p)*(L**2-p)-p*p)>=0
    assert ell>=p and s.simplify(L-p-p/d)>=0
    outer=s.diag(L,*([ell]*(d-1)))

    target=tensor(s.diag(outer,I),s.diag(I,outer))
    total=s.zeros(target.rows)
    a=s.sqrt(L**2-p)
    b=p/a
    w3=(-1+s.I*s.sqrt(3))/2
    assert zero(w3**3-1)
    for k in range(d):
        w=I[:,k]
        W=w*w.T
        J=I.copy()
        J.row_swap(0,k)
        rest=J-w*e.T
        for phase in (s.Integer(1), w3, s.conjugate(w3)):
            for h,f in product((-1,1),repeat=2):
                A=phase*(w*e.T+h*rest).T
                B=s.conjugate(phase)*(w*e.T+f*rest)
                assert matrix_zero(A*B*e-e)
                total+=p*tensor(graph(A),graph(B))/(12*d)
            a1=block(a*e*e.T,phase*ell*e*w.T,b*W)
            a2=block(b*W,-s.conjugate(phase)*ell*w*e.T,a*e*e.T)
            assert a1.rank()==a2.rank()==1
            total+=tensor(a1,a2)/(3*d)
    remainder=s.SparseMatrix((target-total).applyfunc(s.simplify))
    assert all(i==j and r>=0 for (i,j),r in remainder.todok().items())
    assert zero(s.trace(remainder)-4*d*d*(1-p-(a+b)**2/(4*d*d)))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    polynomial_checks()
    for d in (2,3,4,5):
        identity_protocol(d)
    fixed_pair(2,s.Rational(41,50))
    fixed_pair(3,s.Rational(4,5))
    print("OK: scalar identities, four identity protocols, two full product sums.")
