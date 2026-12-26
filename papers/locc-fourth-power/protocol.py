"""Build both trees, execute each readout and compare full physical matrices."""
from math import exp, expm1, sqrt
from itertools import product
import numpy as np


def gamma(s):
    return -expm1(-2*s)/2


def check(x, y, tol=5e-12):
    if not np.allclose(x, y, rtol=tol, atol=tol):
        raise AssertionError(np.max(np.abs(x-y)))


def one_tree(s, m, rev, c=1., k=1., paired=False):
    """Leaves have a type 0, 1 or 2 and two UNnormalized triples."""
    assert s > 0 and c >= 1 and 0 < k <= 1 and (k == 1 or c == 1)
    h = s/m
    r = exp(-h)
    j = np.arange(m)
    after = (j == 0) | (not rev)  # True if A follows B in building order
    if paired:
        assert m%2 == 0
        after = j%2 == 0
        after[-1] = not rev
        order = ''.join('BA' if f else 'AB' for f in after)
        assert 1+sum(l != r for l, r in zip(order, order[1:])) <= m+2
    D = (j*h*exp(h)+expm1(h))/((j+1)*h)
    z = j[~after]*h
    D[~after] = z*exp(h)/(z-(expm1(h)-h))
    assert min(D) >= 1
    H = -expm1(-h)*r**(m-1-j)
    K = np.cumprod(D[::-1])[::-1]/np.where(after, 1., D)
    mean = (H@K)/H.sum()
    var = H@((K-mean)**2)
    tune = 1.-((H@K)-s)/var*(K-mean)
    assert min(tune) > 0
    # Each construction step adds two exit branches on either side.
    space = 4*m+6
    x, y = np.zeros((2, space, 3))
    types = np.zeros(space, int)
    x[:2] = [[1, 0, 1], [0, 1, 0]]
    y[:2] = [1, 0, 1]
    types[0] = 1
    n, w, b = 2, 0., 0.

    def add_B(retention, ratio):
        nonlocal n, w, b
        if retention == 1:
            return
        y[:n] *= retention
        x[n:n+2] = [[0, 1, 1], [1, 0, 0]]
        y[n:n+2] = (1-retention)*np.array([0., ratio, 1.])
        types[n] = 2
        w = (1+w)/retention-1
        b = retention*b+(1-retention)*ratio
        n += 2

    def add_A(factor):
        nonlocal n, w, b
        if factor == 1:
            return
        x[:n, 1] *= factor
        y[:n, 1] *= factor
        x[:n] /= factor
        b *= factor
        t = 1/(1+w)
        x[n:n+2] = (1-1/factor)*np.array([t, 0., 1.])
        y[n:n+2] = [[t, 0, 1], [0, b, 0]]
        types[n] = 1
        n += 2
        scale = (1+w)/(1+w/factor)
        x[:n, 0] *= scale
        y[:n, 0] *= scale
        w /= factor

    for i in range(m):
        if after[i]:
            add_B(r, tune[i])
            add_A(D[i])
        else:
            add_A(D[i])
            add_B(r, tune[i])
        check(w, (i+1)*h)
    check(b, s)
    add_A(c)
    add_B(k, 1.)
    u = k/(1+s/c)
    v = 1-k*exp(-s)
    d = np.array([u, 1+k*(c*s-1), 1.])
    check(np.array([1/(1+w), b, 1.]), d)
    x, y, types = x[:n], y[:n], types[:n]
    check(x.T@y, np.tile(d, (3, 1)))
    assert min(x.min(), y.min()) >= 0
    for i, target in enumerate((u, v)):
        a, z = x[types == i+1], y[types == i+1]
        check(a[:, 1-i]+z[:, 1-i], 0.)
        check(a[:, i]@z[:, 2], target)
        check(a[:, 2]@z[:, i], target)
    residual = x[types == 0].T@y[types == 0]
    check(residual[2, [0, 2]], 0.)
    mass = x[types == 2, 2]@y[types == 2, 2]
    return mass, x, y, types


def trees(s, m, c, k, paired):
    g = 1-k+k*gamma(s)/c
    l, x, y, a = one_tree(s, m, False, c, k, paired)
    h, z, w, b = one_tree(s, m, True, c, k, paired)
    assert l < g < h
    p = (h-g)/(h-l)
    # The shared coin is absorbed in the first local effect.
    return np.vstack([p*x, (1-p)*z]), np.vstack([y, w]), np.r_[a, b], p


def frame(d, dim):
    if dim == 3:
        return np.diag(1/np.sqrt(d))
    values, vectors = np.linalg.eigh(np.diag(d[:2])+np.ones((2, 2)))
    r = (vectors/np.sqrt(values))@vectors.T
    return np.vstack([r.T, r.sum(axis=1)])


def pair(a, b):
    return np.einsum('...i,...j->...ij', a, b).reshape(*a.shape[:-1], -1)


def project(t):
    return np.outer(t, t.conj())


def mix(t):
    return t.T@t.conj()


def local_output(r, i, vector):
    z = np.array(vector, complex)
    return np.kron(z/np.linalg.norm(z), r[i])


def readout(dim, x, y, types, d):
    """Use local signs, phases and output vectors, retaining no extra flags."""
    a, b = frame(np.ones(3), dim), frame(d, dim)
    hit = [1, 0], [1, 0], [0, 1]
    miss = [0, 1], [0, 1], [1, 0]
    special = {(0, 1): ([1, 1], [1, -1]),
               (1, 0): ([1, -1], [1, 1]),
               (0, 2): ([1j, 1], [1, 1]),
               (1, 2): ([1j, -1], [1, 2]),
               (2, 1): ([1, 0], [0, -1])}
    M = np.zeros((3 if dim == 3 else 7, dim**2, dim**2), complex)
    J = np.zeros((4*dim**2, 4*dim**2), complex)
    residual = x[types == 0].T@y[types == 0]
    for i, j in product(range(3), repeat=2):
        w = residual[i, j]
        if w == 0:
            continue
        diag = w*project(np.kron(a[i], b[j]))
        if i == j:
            assert i != 2
            pos = 0 if dim == 3 else 2*i
            M[pos:pos+2] += diag/2
            f, g = hit[i], hit[j]
        elif dim == 3:
            M[2] += diag
            f, g = miss[i], miss[j]
        else:
            pos = 4 if i+j == 1 else (6 if (i, j) == (1, 2) else 5)
            M[pos] += diag
            f, g = special[i, j]
        J += w*project(np.kron(local_output(a, i, f), local_output(b, j, g)))
    for i in (0, 1):
        U, V = np.sqrt(x[types == i+1]), np.sqrt(y[types == i+1])
        phases = [1, 1j] if dim == 3 else [1j]
        for phase, alpha, beta in product(phases, (1, -1), (1, -1)):
            left = U[:, [i]]*a[i]+alpha*phase*U[:, [2]]*a[2]
            right = V[:, [i]]*b[i]+beta*phase*V[:, [2]]*b[2]
            pos = (0 if dim == 3 else 2*i) + (alpha != beta)
            M[pos] += mix(pair(left, right))/(4*len(phases))
        for omega in np.exp((2j*np.pi/3)*np.arange(3)):
            left = np.hstack([U[:, [i]]*a[i], omega*U[:, [2]]*a[2]])
            right = np.hstack([V[:, [i]]*b[i], omega*V[:, [2]]*b[2]])
            J += mix(pair(left, right))/3
    return M, J


def targets(dim, d, v, g, coh):
    """Build the formulas in Section 2 directly in physical bases."""
    u, y, _ = d
    T, G, C = (u, v), (1-g, g), (u, coh)
    a = frame(np.ones(3), dim)
    b = frame(d, dim) if dim == 2 else np.eye(3)
    e = lambda i, j: np.kron(a[i], b[j])
    outer = lambda z, w: np.outer(z, w.conj()) + np.outer(w, z.conj())
    M = []
    if dim == 3:
        for sign in (1, -1):
            mat = sum(project(e(i, i)) for i in range(3))
            for i in range(2):
                mat += T[i]*(project(e(i, 2))+project(e(2, i))/d[i])
                mat += sign*C[i]/sqrt(d[i])*outer(e(i, 2), e(2, i))
            M.append(mat/2)
        M.append(np.eye(9)-sum(M))
        def lift(flip):
            V = np.zeros((6, 3))
            for j in range(3):
                V[3*((j == 2) ^ flip)+j, j] = 1
            return np.kron(V, V)
        D, E = lift(0), lift(1)
        J = 2*D@M[0]@D.T + E@M[2]@E.T
    else:
        for i, sign in product((0, 1), (1, -1)):
            z, w = e(i, i), e(2, 2)
            f, h = e(i, 2), e(2, i)
            M.append((d[i]*project(z)+G[i]*project(w)+
                      T[i]*(project(f)+project(h))+
                      sign*C[i]*(outer(f, h)-outer(z, w)))/2)
        M.extend([y*project(e(0, 1))+u*project(e(1, 0)),
                  (1-u)*project(e(0, 2))+(y-v)*project(e(2, 1)),
                  (1-v)*project(e(1, 2))])
        def basis(r):
            return np.stack([np.kron([1, 0], r[0]), np.kron([1, 0], r[1]),
                             np.kron([0, 1], r[2]), np.kron([0, 1], r[0])], axis=1)
        V = np.kron(basis(a), basis(b))
        col = lambda i, j: V[:, 4*i+j]
        J = sum(d[i]*project(col(i, i)) for i in range(3)).astype(complex)
        for i in range(2):
            z, w = col(i, 2), col(2, i)
            J += T[i]*(project(z)+project(w)) + C[i]*outer(z, w)
        p1 = lambda z: [z, 0, 0, 1]
        p2 = lambda z: [0, z, -1, 1]
        q = lambda z: [1, 1, z, 0]
        for weight, l, r in [(y/4, p1(1), p2(1)), (u/4, p2(1), p1(1)),
                             ((1-u)/4, p1(1j), q(1)), ((1-v)/10, p2(1j), q(2)),
                             (y-v, q(0), p2(0))]:
            J += weight*project(V@np.kron(l, r))
    return np.array(M), J


def validate(M, J, dim):
    check(M.sum(axis=0), np.eye(dim**2))
    Z = J.reshape([2, dim, 2, dim]*2)
    check(np.einsum('aibjakbl->ijkl', Z).reshape(dim**2, dim**2), np.eye(dim**2))
    for mat in [*M, J]:
        check(mat, mat.T.conj())
        assert np.linalg.eigvalsh(mat)[0] >= -5e-12


def run(s, m, c=1., k=1., paired=False):
    x, y, types, p = trees(s, m, c, k, paired)
    d = np.array([k/(1+s/c), 1+k*(c*s-1), 1.])
    v, g = 1-k*exp(-s), 1-k+k*gamma(s)/c
    i2 = types == 2
    check(x[i2, 2]@y[i2, 2], g)
    z, w = np.sqrt(x[i2, 1]*y[i2, 2]), np.sqrt(x[i2, 2]*y[i2, 1])
    error = np.sum((z-w)**2)/2
    check(v-z@w, error)
    assert 0 < error < v
    errors = []
    for dim in (3, 2):
        M, J = readout(dim, x, y, types, d)
        M0, J0 = targets(dim, d, v, g, v)
        M1, J1 = targets(dim, d, v, g, v-error)
        for pair_mats in [(M, J), (M0, J0)]:
            validate(*pair_mats, dim)
        check(M, M1)
        check(J, J1)
        errors.extend([max(np.linalg.norm(Z, 2) for Z in M-M0), np.linalg.norm(J-J0, 2)])
    check(errors[:2], np.array([.5, 1.])*error/sqrt(d[1]))
    return p, error, *errors


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so checks are enabled.')
    for paired in (True, False):
        print('Paired' if paired else 'Uniform order')
        print('s c k   m    weight    gap           M3            J3            M2            J2')
        for s, c, k in [(1, 1, 1), (.5, 1.6, 1), (1.5, 1, .7), (.3, 1, .4), (2, 3, 1)]:
            for m in (8, 16, 32, 64, 128):
                p, *r = run(s, m, c, k, paired)
                print(s, c, k, '%3d  %.6f  '%(m, p), '  '.join('%.6e'%t for t in r))
    print('OK. All four signatures, diagonal data, mass, coherence, positivity and completeness.')
