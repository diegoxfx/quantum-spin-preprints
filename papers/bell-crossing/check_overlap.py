"""Regression checks for partially distinguishable flags. No search for optima."""
from fractions import Fraction as Q
from math import prod

import numpy as np

rng = np.random.default_rng(790319)
I = np.eye(2, dtype=complex)
S = np.eye(4)[[0, 2, 1, 3]]
J = np.array([[0., 1.], [-1., 0.]])
W0 = np.eye(4) / 2
W1 = S / 2
singlet = J.ravel()/np.sqrt(2)


def same(x, y):
    np.testing.assert_allclose(x, y, atol=3e-10, rtol=3e-10)


def rand():
    return rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))


def sv2(m):
    return np.linalg.svd(m, compute_uv=False)**2


def unimodular():
    # Keep the condition number moderate.
    u, _, v = np.linalg.svd(rand())
    d = np.exp(rng.uniform(-1, 1))
    m = u @ np.diag([d, 1/d]) @ v
    return m / np.sqrt(np.linalg.det(m))


def flag(q):
    return np.array([q, np.sqrt(max(0., 1-abs(q)**2))])


def check_input(values):
    c = prod(values)
    x, y, r = c.real, c.imag, abs(c)
    f = np.stack([flag(1.), flag(values[0])])
    for v in values[1:]:
        f = np.stack([np.kron(f[0], flag(1.)), np.kron(f[1], flag(v))])
    same(np.vdot(*f), c)
    normalized = (np.outer(f[0], W0.ravel()) +
                  np.outer(f[1], W1.ravel())) / np.sqrt(2+x)
    same(np.linalg.norm(normalized), 1.)
    if c == -1:
        same(normalized, np.outer(f[0], (W0-W1).ravel()))
        return
    plus = f.sum(axis=0)
    residual = f[0] - plus*(np.vdot(plus, f[0]) / np.vdot(plus, plus))
    same(np.vdot(residual, residual), (1-r*r)/(2*(1+x)))
    pf = (1-r*r)/(2*(1+x)*(2+x))
    if r < 1-1e-10:
        state = (residual.conj()/np.linalg.norm(residual)) @ normalized
        same(state, np.sqrt(pf)*(W0-W1).ravel())
    t = y/(1+x)
    # Both components have squared norm 2 and inner product 2c.
    cost = 4*(1+t*t)-4*((1-1j*t)**2*c).real
    same(cost, 16*pf*(1+x/2))
    a, b = abs(values[0]*values[2]), abs(values[1]*values[3])
    # Rephase so the two overlaps are nonnegative.
    left, right = flag(a), flag(b)
    v = (np.kron(np.outer(flag(1), flag(1)), W0)
         - np.kron(np.outer(left, right), W1))/np.sqrt(2)
    spectrum = sv2(v)
    same(spectrum.sum(), 1-r/2)
    same(spectrum[0], (1+a)*(1+b)/8)
    same(spectrum[1:].sum(), (7-a-b-5*r)/8)


def check_success():
    m = unimodular()
    k1, k2, k3, k4 = (unimodular() for _ in range(4))
    a = [k1, np.linalg.solve(k1, m).T, k3, -np.linalg.solve(k3, m).T]
    b = [k2, np.linalg.solve(k4, m).T, k4, np.linalg.solve(k2, m).T]
    def image(blocks, w):
        return (np.kron(blocks[0], blocks[2]) @ w @
                np.kron(blocks[1], blocks[3]).T)
    plus, minus = image(a, W0), image(b, W1)
    same(plus+minus, W1-W0)
    s = sv2(m)[0]**2
    p = (s+2+1/s)/2
    same(2*np.linalg.norm(plus)**2, p)
    same(2*np.linalg.norm(minus)**2, p)
    for z in (1., -1., 1j, np.exp(2j*np.pi*rng.random())):
        u = abs(1-z)**2/4
        spectrum = sv2(plus + z*minus)
        same(spectrum, sorted([u*s, u, u/s, 1-u], reverse=True))
        assert spectrum[1:].sum()+1e-10 >= min(1., 3*u)
        if u >= .5:
            assert spectrum[1:].sum()+1e-10 >= 1+1/(4*p)
    x, y = rand(), rand()
    h, g = I+x@x.conj().T, I+y@y.conj().T
    t, v = rng.normal(), np.exp(rng.normal())
    alpha, beta = 1+1j*t, 1-1j*t
    for m1, m2 in ((v*h, g/v), (v*I, h@g/v)):
        assert (abs(np.linalg.det(alpha*m1+beta*m2))+1e-10 >=
                abs(np.linalg.det(m1+m2)))


def check_grid():
    r = np.linspace(0, 1, 1201)[:-1, None]
    ct = np.linspace(-1, 1, 1001)[None, :]
    x = r*ct
    pf = (1-r*r)/(4*(1+x))
    tail = (7-2*np.sqrt(r)-5*r)/8
    factor = np.minimum(1, 1.5*(1+ct))
    upper = np.minimum((1-x/2)/3, np.divide(
        tail, factor, out=np.full_like(x, np.inf), where=factor > 0))
    upper = np.where(ct >= 0, np.minimum(upper, 2*tail/(np.sqrt(1+tail)+1)), upper)
    assert np.all(upper+1e-13 >= pf)
    assert np.all(upper <= 3*pf+1e-13)
    assert np.all(upper[:, 500] <= 2*pf[:, 500]+1e-13)
    return x.size


same(W0-W1, np.outer(singlet, singlet))
for x, target in ((Q(1, 2), Q(1, 10)), (Q(0), Q(3, 16)), (-Q(1, 2), Q(1, 2))):
    assert Q(3, 4)/(2*(1+x)*(2+x)) == target
for c in (0, 1, -1, 1j, -.5, .5, .5j):
    check_input([1, 1, 1, c])
for _ in range(160):
    phases = np.exp(2j*np.pi*rng.random(4))
    check_input(phases*rng.uniform(.3, 1., size=4))
    check_input(phases*np.array([1., 1., .95, .83]))
    check_input(phases*np.array([1., .83, 1., .95]))
    check_success()
print("OK: flag projection, complex test, Schmidt spectra and", check_grid(), "grid points")
