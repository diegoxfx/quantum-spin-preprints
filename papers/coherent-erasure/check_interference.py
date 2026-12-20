"""Independent small checks for Distributed coherent erasure.
Python 3.10+ and NumPy. Run with python check_interference.py.
No network or data files. Numerical tests supplement the arguments in the text.
"""
from itertools import product, combinations
from math import sqrt, sinh, log, exp
import numpy as np

rng = np.random.default_rng(64250)
tol = 2e-11
largest = 0.0


def check(x, y):
    global largest
    err = float(np.max(abs(np.asarray(x) - np.asarray(y))))
    assert err < tol, err
    largest = max(largest, err)


def message(C, Q):
    # Check the complete orthogonality and overlap equations in Lemma 3.2,
    # including Schmidt weight zero, arbitrary phases via the Schmidt bases.
    D = 2**Q
    G = 2**C
    size = D*D*G
    T = rng.normal(size=(G, D, D))
    if size > 1 and D > 1:
        T[0, -1, :] = 0
    T = abs(T)/np.linalg.norm(T)
    overlap = np.zeros((size, size))
    norm0 = 0
    norm1 = np.zeros(size)
    for a in range(G):
        rows = np.linalg.norm(T[a], axis=1)
        # R sends one vector in each orthogonal row subspace to label i.
        R = np.zeros((D, D*size))
        for i in range(D):
            for j in range(D):
                b = a*D**2 + i*D + j
                norm1[b] += 1
                if rows[i]:
                    R[i, j*size+b] = T[a, i, j]/rows[i]
        check(R@R.T, np.diag((rows > 0).astype(float)))
        norm0 += rows@rows
        for i in range(D):
            for j in range(D):
                b = a*D**2 + i*D + j
                overlap[b] = rows[i]*R[i, j*size:(j+1)*size]
    check(norm1, 1)
    check(norm0, 1)
    check(overlap, np.diag(T.ravel()))


def balanced_vectors(M):
    # Zero diagonal for a real symmetric traceless matrix.
    n = len(M)
    if n == 1:
        return np.eye(1)
    s, U = np.linalg.eigh(M)
    c = np.sqrt(np.clip(s[-1]/(s[-1]-s[0]), 0, 1)) if s[-1]-s[0] > 1e-14 else 1
    v = c*U[:, 0]+sqrt(1-c*c)*U[:, -1]
    B = np.linalg.qr(v[:, None], mode="complete")[0][:, 1:]
    return np.column_stack((v, B@balanced_vectors(B.T@M@B)))


def product_basis(M, dims):
    if len(dims) == 1:
        yield from balanced_vectors(M).T
        return
    n, m = dims[0], len(M)//dims[0]
    for v in balanced_vectors(np.einsum("abcb->ac", M.reshape(n, m, n, m))).T:
        X = np.kron(v[:, None], np.eye(m))
        for w in product_basis(X.T@M@X, dims[1:]):
            yield np.kron(v, w)


Q = np.array([np.eye(2), [[0, 1j], [1j, 0]], [[0, 1], [-1, 0]],
              [[1j, 0], [0, -1j]]], dtype=complex)


def balanced_example(dims):
    prob = [rng.dirichlet(np.ones(n)) for n in dims]
    p, basis = np.ones(1), np.ones((1, 1, 1), complex)
    for d, v in zip(dims, prob):
        p = np.kron(p, v)
        basis = np.array([np.kron(U, V) for U in basis for V in Q[:d]])
    n = len(p)
    w = rng.normal(size=n)+1j*rng.normal(size=n)
    w /= np.linalg.norm(w)
    e = np.array(list(product_basis(np.outer(w, w.conj()).real-np.diag(p), dims)))
    check(e@e.T, np.eye(n))
    probs = (e**2)@p
    check(probs, abs(e@w)**2)
    U = e*np.sqrt(p)[None, :]*(e@w.conj()/probs)[:, None]
    check(probs@U, w.conj()*np.sqrt(p))
    check(U.T@(probs[:, None]*U.conj()), np.diag(p))
    for u in U:
        A = np.einsum("i,ijk->jk", u, basis)
        check(A.conj().T@A, np.eye(len(A)))


def flat():
    for n in range(1, 9):
        for r in range(1, n+1):
            v = np.zeros(n)
            ct = 0
            for subset in combinations(range(n), r):
                v[list(subset)] += 1/sqrt(r)
                ct += 1
            v /= ct
            check(np.linalg.norm(v-1/sqrt(n)), 1-sqrt(r/n))


def mask(n):
    words = np.array(list(product(range(2), repeat=n)))
    a = np.array(list(product(range(3), repeat=n-1)), dtype=int)
    phases = np.column_stack([a, -a.sum(axis=1)])
    M = np.exp(2j*np.pi*(words@phases.T)/3)
    E = np.eye(2**n)
    E[0, -1] = E[-1, 0] = 1
    check(M@M.conj().T/len(phases), E)


def tomography():
    # Check the local factors against an arbitrary complex map.
    d = 4
    M = rng.normal(size=(d, d, d, d))+1j*rng.normal(size=(d, d, d, d))
    O = np.zeros((d, d), complex)
    O[0, 2] = 1
    for j in [0, 1]:
        e = np.eye(d)
        z = 0j
        for phase, axis in product(np.exp(2j*np.pi*np.arange(3)/3), (0, 1)):
            y = (e[0]+phase*e[2+j])/sqrt(2)
            out = np.einsum("abcd,c,d->ab", M, y, y.conj())
            obs = O+O.T if axis == 0 else -1j*(O-O.T)
            z += 1j**axis*np.trace(obs@out)*phase.conjugate()/3
        check(z, M[2, 0, 2+j, 0])


def profiles():
    nodes, weights = np.polynomial.legendre.leggauss(96)
    for L in (1, 2, 2*log(4), 3, 7, 10, 15, 30):
        E = exp(L/2)
        a = sqrt(E)/2 if E <= 4 else E-.5*sqrt(3*E*(E-1))
        prediction = .5 if E <= 4 else sqrt(E)/(E-1)*(log(a)+1-a/E)
        value = budget = base = 0
        limits = [0, max(log(a), 0), log(E)]
        for low, high in zip(limits, limits[1:]):
            y = .5*((high-low)*nodes+high+low)
            dx = .5*(high-low)*np.exp(y)*weights
            m = np.minimum(1, a*np.exp(-y))
            budget += dx@(m*m)/(E-1)
            value += dx@(m*np.exp(-y))*sqrt(E)/(E-1)
            base += dx@np.exp(-y)*sqrt(E)/(E-1)
        check(value, prediction)
        check(budget, .25)
        check(base, (L/4)/sinh(L/4))


if __name__ == "__main__":
    for c, q in product(range(3), repeat=2):
        message(c, q)
    for dims in [(4,), (2, 3), (4, 4), (2, 3, 4), (4, 4, 4)]:
        balanced_example(dims)
    for n in range(1, 6):
        mask(n)
    flat()
    tomography()
    profiles()
    print(f"Message, orbit, flat-spectrum, mask, tomography and profile tests passed. Max residual {largest:.3g}.")
