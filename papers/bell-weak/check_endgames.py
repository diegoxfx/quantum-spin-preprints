"""Check the endgame formulas. Python 3 and NumPy, run without -O."""
from fractions import Fraction as F
from itertools import product
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")

rng = np.random.default_rng(20261229)
I = np.eye(2, dtype=complex)
J = np.array([[0, 1], [-1, 0]], complex)
paulis = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
adj = lambda x: x.conj().T
signs = (-1, 1)


def equal(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-7, atol=2e-8)


def mat(n, m):
    return (rng.normal(size=(n, m)) + 1j*rng.normal(size=(n, m)))/2


def invertible(n=2):
    a, _, b = np.linalg.svd(mat(n, n))
    return (a*rng.uniform(.7, 1.3, n))@b


def root(a, e=.5):
    v, u = np.linalg.eigh(a)
    assert v.min() > 1e-10
    return (u*(v**e))@adj(u)


def psi(k):
    a, b, c, d = [np.split(m, 2, axis=1) for m in k]
    match0 = np.einsum("ab,cd->abcd", a[0]@b[0].T, c[0]@d[0].T)
    match1 = np.einsum("ad,cb->abcd", a[1]@d[1].T, c[1]@b[1].T)
    return (match0+match1)/np.sqrt(8)


def sm(a):
    return np.linalg.svd(a, compute_uv=False)[-1]


def continuation(k, t):
    a, b, c, d = t
    v = a@d.T
    equal(v@c@b.T, -I)
    h = []
    compressed = []
    for m, z in zip(k, t):
        l = np.hstack([I, z])
        w = l@np.linalg.pinv(m)
        equal(w@m, l)
        p = root(w@adj(w), -.5)
        equal(p, root(l@np.linalg.pinv(adj(m)@m)@adj(l), -.5))
        h.append(p)
        u = p@w
        equal(u@adj(u), I)
        equal(u@m, p@l)
        compressed.append(u@m)
    g = h[0]@J@np.linalg.inv(v.T)@h[2].T
    r = h[1]@J@v@h[3].T
    pg = np.einsum("ac,bd->abcd", g, r)/np.sqrt(8)
    equal(psi(compressed), pg)
    minimal = sm(g)*sm(r)
    equal(sm(pg.reshape(4, 4)), minimal/np.sqrt(8))
    for j, pair in enumerate((g, r)):
        flt = sm(pair)*np.linalg.inv(pair)
        equal(np.linalg.norm(flt, ord=2), 1.)
        compressed[j] = flt@compressed[j]
    ans = psi(compressed)
    equal(ans, np.einsum("ac,bd->abcd", I, I)*minimal/np.sqrt(8))
    equal(np.vdot(ans, ans).real, minimal**2/2)
    return minimal**2/2


def trial(r):
    a, b, d = (invertible() for _ in range(3))
    c = -np.linalg.inv(a@d.T)@np.linalg.inv(b.T)
    t = [a, b, c, d]
    k = [invertible(n)@np.vstack([np.hstack([I, z]), mat(n-2, 4)]) for z, n in zip(t, r)]
    continuation(k, t)
    if r == (3, 2, 3, 2):
        # Transport the two kernel constraints and recover the solution.
        va, vc = (adj(np.linalg.svd(k[i])[2])[:, -1] for i in (0, 2))
        x = np.column_stack([va[2:], -d.T@vc[:2]])
        y = np.column_stack([-va[:2], -np.linalg.inv(b.T)@vc[2:]])
        assert abs(np.linalg.det(x)) > 1e-8
        equal(y@np.linalg.inv(x), a)


def test_bias():
    # Use arbitrary complex data bases, an exceptional site and complex phases.
    r = rng.uniform(.01, .95, 4)
    data = []
    for ri in r:
        u = rng.normal(size=3)
        data.append(I+ri*np.einsum("i,ijk->jk", u/np.linalg.norm(u), paulis))
    j = rng.integers(4)
    z = np.exp(1j*rng.uniform(0, 2*np.pi, 4))
    z[j] *= rng.uniform(0, .9)
    c = np.prod(z)
    k = (1-abs(c)**2)/(2+2*c.real)
    assert k <= (1-c.real)/2+1e-12
    m = []
    t = []
    for i, (p, l) in enumerate(zip(data, z)):
        if i == j:
            m.append(root(np.kron([[1, l], [l.conjugate(), 1]], p)))
            t.append(-I/np.prod(np.delete(z, j)))
        else:
            m.append(root(p)@np.hstack([I, l*I]))
            t.append(l*I)
    val = continuation(m, t)
    expected = k/2
    for i in (0, 1):
        x, y = r[i], r[i+2]
        d = (1-x*x)*(1-y*y)
        t0 = np.trace(data[i]@(2*I-data[i+2])).real/2
        f = t0-np.sqrt(t0*t0-d)
        assert f <= (1-max(x, y))*(1-(t0-1)/max(x, y))+1e-10
        expected *= f
    equal(expected, val)
    assert val >= k/2*np.prod(1-r)-1e-10


def adaptive(seed):
    # Later Pauli axes depend on both previous kinds of signs.
    r = [.12, .67, .38, .45]
    mu = np.zeros(5)
    total = 0
    for row in product(signs, repeat=8):
        data = []
        flag = []
        for i in range(4):
            before = sum((l+1)*s for l, s in enumerate(row[:2*i]))
            a = (before+seed*(i+1)) % 3
            data.append(I+row[2*i]*r[i]*paulis[a])
            flag.append(row[2*i+1]*(.6 if i == 2 else 1.))
        w = 1-np.prod(flag)
        x, y = [np.trace(data[i]@(2*I-data[i+2])).real/2 for i in (0, 1)]
        mu += w*np.array([1, x, y, x*y, np.prod(1-np.array(r))])/256
        total += w*np.prod([t-np.sqrt(t*t-(1-r[i]**2)*(1-r[i+2]**2))
                            for i, t in enumerate((x, y))])/256
    equal(mu[:4], np.ones(4))
    lo = np.prod([1-np.sqrt(1-(1-r[i]**2)*(1-r[i+2]**2)) for i in (0, 1)])
    hi = np.prod([1-max(r[i], r[i+2]) for i in (0, 1)])
    assert lo-1e-10 <= total <= hi+1e-10


def obstruction(r):
    rho = (1+1/(1+r*r))/2
    hit = graph = neg = negphys = negwin = mass = 0
    for e, f, a, b, c, d in product(signs, repeat=6):
        delta = a*b*c*d
        k = (1-rho*delta)/2
        weight = k*((1-r*r) if e == f else (1-r)**2)/2
        p = [tuple(1+sign*r*g for g in signs) for sign in (e, f)]
        blocks = [p[0], (1, 1), p[1], (1, 1)]
        factors = (a, d, c*rho, b)
        cross = sum(np.prod([blocks[i][j]*factors[i] for i in range(4)]) for j in range(2))/F(2)
        for offset in range(2):
            test = 1
            for i in (offset, offset+2):
                j = (i+1) % 4
                test *= (1+sum(u*v for u, v in zip(blocks[i], blocks[j]))/F(2))/2
            assert test-cross == 1-rho*delta*(1+e*f*r*r)
            assert (test-cross < 0) == (delta == 1 and e == f)
        law = 1+cross/2
        assert law >= weight > 0
        mass += law/64
        hit += weight/64
        graph += k*(1-r)**2/128
        if cross > 1:
            neg += F(1, 64)
            negphys += law/64
            negwin += weight/64
    assert mass == 1 and hit == (1-r)/4 and graph == (1-r)**2/4
    assert neg == F(1, 4) and negphys == (1+rho*(1+r*r)/2)/4
    assert negwin == (1-rho)*(1-r*r)/16


if __name__ == "__main__":
    for _ in range(40):
        for dims in [(2, 2, 2, 2), (4, 2, 2, 2), (3, 2, 3, 2), (3, 3, 4, 4)]:
            trial(dims)
    for _ in range(120):
        test_bias()
    for i in range(3):
        adaptive(i)
    for l in range(1, 61):
        obstruction(F(l, 61))
    obstruction(F(1, 2))
    print("OK: 160 support trials, 120 complex cuts, 768 adaptive records, 3904 rational records.")
