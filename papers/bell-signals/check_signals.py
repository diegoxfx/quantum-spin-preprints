"""Optional numerical checks of the phase and readout constructions.

Use Python 3 with NumPy and leave assertions enabled. The proof uses no
roundoff estimates and does not depend on these tests.
"""
from itertools import product
from functools import reduce
import numpy as np

rng = np.random.default_rng(1735)
I = np.eye(2)
J = np.array([[0., 1.], [-1., 0.]])
X, Z = I[::-1], np.diag([1., -1.])
kron = lambda *x: reduce(np.kron, x)
adj = lambda a: a.conj().T
sq = lambda x: np.vdot(x, x).real
peak = 0.0


def compare(a, b, tol=1.e-9):
    global peak
    err = np.max(np.abs(a-b)) / max(1., float(np.max(np.abs(b))))
    peak = max(peak, err)
    assert err < tol, err


def complex_array(shape):
    return rng.standard_normal(shape) + 1j*rng.standard_normal(shape)


def links(m, n, flip=False):
    v = np.einsum('ij,kl->ijkl', m, n)
    if flip:
        v = v.transpose(0, 3, 2, 1)
    return v.ravel()


def flags():
    a, b = links(I, I)/2, links(I, I, True)/2
    table = np.zeros((3, 4))
    for signs in product([-1, 1], repeat=4):
        par = np.prod(signs)
        for h, ph in enumerate([1, -1]):
            v = (a + par*ph*b)/np.sqrt(32)
            if par < 0:
                table[0, h] += sq(v)
                table[0, 2+h] += abs(np.vdot(a-b, v))**2
                continue
            for i, k in product(range(2), repeat=2):
                branch = v.reshape((2,)*4)[i, :, k, :]
                if i != k:
                    table[1, h] += sq(branch)
                    table[1, 2+h] += abs(np.vdot(X/np.sqrt(2), branch))**2/2
                else:
                    table[2, h] += sq(branch)
                    table[2, 2+h] += sq(branch)/4
    compare(table, np.array([[2, 6, 2, 0], [2, 2, 1, 0], [4, 0, 1, 0]])/8)
    print("Sixteen sign tuples and the even data readings", table, sep="\n")


def twirl(e):
    # Independent phase average. Use the exact indicator for the
    # three differences being zero modulo three.
    f = np.indices((4,)*4).reshape(4, 256)//2
    mask = (f[:3]-f[3:]) % 3
    e = e*np.all(mask[:, :, None] == mask[:, None, :], axis=0)
    # The four averages commute. Each generator is a signed permutation.
    for s, link in [(0, [0, 1]), (0, [2, 3]), (1, [0, 3]), (1, [2, 1])]:
        total = np.zeros_like(e)
        for p in (I, X, Z, X@Z):
            m = np.eye(4)
            m[2*s:2*s+2, 2*s:2*s+2] = p
            v = kron(*(m if i in link else np.eye(4) for i in range(4)))
            ix = np.abs(v).argmax(axis=0)
            sg = v[ix, np.arange(256)]
            total += (sg[:, None]*sg[None, :])*e[np.ix_(ix, ix)]
        e = total/4
    return e


def roots(m, power=.5):
    val, vec = np.linalg.eigh(m)
    assert min(val) > -1.e-10
    return (vec*(np.maximum(val, 0)**power))@adj(vec)


def full():
    b0, bp = I[0], np.array([1., 1.])/np.sqrt(2)
    u = np.stack([kron(*([I[s]]*4))[:, None]*links(I, I, bool(s))[None, :]/2
                  for s in (0, 1)])
    u = u.reshape((2,)*9).transpose(1, 5, 2, 6, 3, 7, 4, 8, 0).reshape(256, 2)
    compare(adj(u)@u, I)
    k = kron(np.c_[I, -I], *([np.c_[I, I]]*3))
    e = twirl(k.T@k)
    compare(e, np.eye(256)-u@X@u.T/2)
    for p in (0, .25, .27, 1/3):
        target = (1-2*p)*I+p*X
        lines = np.linalg.qr(complex_array((5, 2)))[0]@roots(target)
        total = (2*p*e).astype(complex)
        for b in lines:
            m = 4*kron(kron(b, b0), np.r_[bp, bp], np.r_[b0, b0], np.r_[bp, bp])
            compare(m@u, b)
            ee = twirl(np.outer(m.conj(), m))
            cross = b[0].conjugate()*b[1]
            expected = np.diag(np.repeat(abs(b)**2, 128))
            expected = expected + u@np.array([[0, cross], [cross.conjugate(), 0]])@u.T
            compare(ee, expected)
            total += ee
        compare(total, np.eye(256))
    print("Full 256-dimensional averages and complex row decompositions passed")


def distortion():
    target = np.einsum('ik,jl->ijkl', I, I).ravel()/2
    for _ in range(1000):
        m = complex_array((2, 2))+2*I
        eta, z = complex_array(2)+1
        n = eta*np.linalg.inv(m).T
        a, b = links(m, n), links(z*m@J, n@J/z, True)
        compare(a+b, 2*eta*target)
        compare(np.vdot(target, a-b), 0.)
        lo, hi = np.linalg.svd(m, compute_uv=False)[::-1]
        compare(sq(a-b)/sq(a+b), 3+(hi/lo-lo/hi)**2)
    print("One thousand exact-output identities passed")


def vectorize(h):
    return np.array([h[0, 0].real, h[1, 1].real, h[0, 1].real, h[0, 1].imag])


def read(w, effects, sites):
    gram = adj(w)@w
    compare(gram, effects.sum(axis=0))
    if len(sites) == 1:
        inv = np.linalg.pinv(w)
        meas = [adj(inv)@e@inv for e in effects]
        compare(sum(meas), w@inv)
        return np.stack([adj(w)@m@w for m in meas])
    if sites[0] == 1:
        return read(w, effects, sites[1:])
    assert sites[0] == 2
    other = np.eye(np.prod(sites[1:]))
    pauli = [X, Z, 1j*J]
    data = np.stack([vectorize(adj(w)@kron(h, other)@w) for h in pauli], axis=1)
    active = np.flatnonzero(np.trace(effects, axis1=1, axis2=2).real > 1.e-11)
    if len(active) < 2 or np.linalg.matrix_rank(gram, tol=1.e-11) == 1:
        return np.stack([gram*np.trace(e)/np.trace(gram) for e in effects])
    mat = np.stack([vectorize(effects[i]) for i in active], axis=1)
    vals, vec = np.linalg.eigh(data.T@(np.eye(4)-mat@np.linalg.pinv(mat))@data)
    v = vec[:, 0]
    h = sum(u*j for u, j in zip(v, pauli))
    coeff = np.zeros(len(effects))
    coeff[active] = np.linalg.lstsq(mat, data@v, rcond=None)[0]
    compare(mat@coeff[active], data@v)
    m = -1/max(1., coeff.max())
    p = 1/max(1., -coeff.min())
    sums = []
    for t, prob in [(m, p/(p-m)), (p, -m/(p-m))]:
        ev, col = np.linalg.eigh(prob*(I+t*h))
        keep = np.flatnonzero(ev > 1.e-11)
        k = np.sqrt(ev[keep])[:, None]*adj(col[:, keep])
        es = (prob*(1+t*coeff))[:, None, None]*effects
        sums.append(read(kron(k, other)@w, es, (len(keep),)+sites[1:]))
    return sum(sums)


def local():
    for n in (2, 3, 4, 6):
        for _ in range(5):
            w = np.linalg.qr(complex_array((8, 2)))[0]
            lines = np.linalg.qr(complex_array((n, 2)))[0]
            es = np.stack([np.outer(b.conj(), b) for b in lines])
            compare(read(w, es, (2, 2, 2)), es)
    print("Twenty logical one-way measurement trees passed")


def tables():
    for p in np.linspace(0, 1, 41):
        for q in np.linspace(0, min(p, (1+p)/4), 31):
            r = min(1., max(0., 4*q-p))
            a = r/3
            assert -1.e-12 <= a <= min(1/3, p)+1.e-12
            compare(a+min(q, (p-a)/4), q)
            for t in (1/9, 1/3, 1., 3., 9.):
                b = min(1-p, (1-r)/t)
                assert t*b <= 1-r+1.e-12
                compare(1-p-b, max(0., 1-p-(1-r)/t))
    print("Response scores and likelihood thresholds passed")


if __name__ == "__main__":
    flags()
    full()
    distortion()
    local()
    tables()
    print("Largest scaled discrepancy: %.4g" % peak)
