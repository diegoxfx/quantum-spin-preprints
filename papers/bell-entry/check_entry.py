"""Exact examples for bell-entry. Python 3.10+, SymPy 1.14.0, assertions enabled."""
from itertools import product
from sympy import (I, Matrix, Rational as F, diag, eye, linear_eq_to_matrix,
                   sqrt, symbols, zeros)

if not __debug__:
    raise RuntimeError("Enable assertions")

E = eye(2)
Z2 = zeros(2, 2)


def block(P, X, Q):
    return P.row_join(X).col_join(X.H.row_join(Q))


def system(L, B, N):
    """Solve both directions of the three intertwining equations."""
    t = symbols("w:16")
    W = [Matrix(2, 2, t[i:i+4]) for i in range(0, 16, 4)]
    eq = []
    for i, arrow in enumerate((L, B, N)):
        eq.extend(W[i]*arrow-arrow*W[i+1])
        eq.extend(W[i+1]*arrow.H-arrow.H*W[i])
    A, _ = linear_eq_to_matrix(eq, t)
    u = symbols("x:4")
    X = Matrix(2, 2, u)
    eq = []
    for vector in A.nullspace():
        eq.extend(Matrix(2, 2, vector[:4])*X-X*Matrix(2, 2, vector[12:]))
    K, _ = linear_eq_to_matrix(eq, u)
    return K.nullspace()


def examples():
    L = diag(F(1, 2), F(1, 3))
    z = L*L/2
    fixed = system(L, E, L)
    assert len(fixed) == 2 and all(v[1] == v[2] == 0 for v in fixed)
    diag_x = diag(F(1, 18), -F(1, 8))
    off_x = diag_x*Matrix([[0, 1], [1, 0]])
    for x in [diag_x, off_x]:
        assert (z.H*x).trace() == 0
        assert block(E/4, x, E/4).is_positive_definite
    assert off_x*off_x.H == diag_x*diag_x.H
    H = diag(1, -1)
    assert H*off_x*H == -off_x
    absolute = H*diag_x
    discard = block(absolute, -diag_x, absolute)
    assert discard.is_positive_semidefinite
    assert discard.trace() == F(13, 36)
    assert 1/(1+discard.trace()) == F(36, 49)
    print("First costs 1 and 49/36, optimal probabilities 1 and 36/49.")

    N = Matrix([[4, 1], [1, 4]])/8
    assert len(system(L, E, N)) == 4
    xs = [Matrix(2, 2, lambda i, j: v if (i, j) == (r, s) else 0)
          for v, r, s in product((1, I), range(2), range(2))]
    xs.append(-sum(xs, Z2))
    for x in xs:
        assert block(E/4, x/32, E/4).is_positive_definite
    H = Matrix.hstack(*[Matrix([a.as_real_imag()[i]
                                for i in (0, 1) for a in x]) for x in xs])
    assert H.rank() == 8 and H.nullspace() == [Matrix([1]*9)]
    print("Nine labels, unique uniform balancing law in trace coordinates.")


def presentations():
    for entry in [(2, 1, 0, 3), (I, 1, 0, -2*I),
                  (1, I, I, 2), (2, 0, 0, 2), (-1, 0, 0, 2)]:
        N = Matrix(2, 2, entry)
        W = E+N
        assert N.det()
        x, y = Matrix(symbols("x:2")), Matrix(symbols("y:2"))
        val = (x.T*N*y)[0]
        assert ((val*E+y*x.T).det()-val*(x.T*W*y)[0]).expand() == 0
        if not W.det():
            continue
        M = E-W/W.det()
        assert (M.det()-N.det()/W.det()).simplify() == 0
        for a, b, c, d in product(range(2), repeat=4):
            diff = E[a, b]*N[c, d]+E[a, d]*E[c, b]
            diff -= M[a, b]*W[c, d]+W[a, d]*W[c, b]/W.det()
            assert diff.simplify() == 0
    print("Slice polynomial and alternative presentation verified.")


def preparation():
    # Choose all six isometries equal on the two active coordinates.
    pauli = [E, Matrix([[0, 1], [1, 0]]), diag(1, -1), Matrix([[0, 1], [-1, 0]])]
    signed = pauli+[-x for x in pauli]
    r, s = F(1, 3), F(2, 3)
    M, S = diag(3, 4)/5, diag(5, 12)/13
    P, Q = diag(r/5, 4*r/5), diag(9*s/25, 16*s/25)
    A1, C0 = (2*Q/s)**F(1, 2), (2*P/r)**F(1, 2)
    B = [2*sqrt(r)*M, 2*sqrt(s)*S]

    def complete(maps):
        assert sum((x.H*x for x in maps), zeros(4)).applyfunc(
            lambda x: x.simplify()) == len(maps)*eye(4)

    complete([(B[b]*u).row_join(e*B[1-b]*u)
              for u, b, e in product(pauli, range(2), (-1, 1))])
    complete([E.row_join(A1*w) for w in signed])
    complete([(C0*v).row_join(E) for v in signed])
    for u in signed:
        assert u*u.conjugate().T == E
    for a, b, c, d in product(range(2), repeat=4):
        m0 = B[0][b, a]*C0[c, d]/(2*sqrt(2))
        m1 = B[1][b, c]*A1[a, d]/(2*sqrt(2))
        assert (m0-M[a, b]*sqrt(P[c, d])).simplify() == 0
        assert (m1-S[c, b]*sqrt(Q[a, d])).simplify() == 0
    print("Three complete instruments and unequal matching weights verified.")


if __name__ == "__main__":
    preparation()
    presentations()
    examples()
