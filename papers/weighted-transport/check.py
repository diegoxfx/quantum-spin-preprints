"""Finite-dimensional consistency checks. Python 3, NumPy >=1.24.
These floating point examples neither estimate the uniform constants
nor replace any of the proofs in the companion manuscript.
"""
from math import comb, hypot, exp, log, log1p
import numpy as np


def matfun(h, f):
    r, v = np.linalg.eigh(h)
    return (v * f(r)) @ v.conj().T


def ev(h, t=1):
    return matfun(h, lambda r: np.exp(t * r))


def herm(rng, n):
    x = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (x + x.conj().T) / (4 * np.sqrt(n))


def generator():
    """Integrate against f, compare the CP jump and the tilted identity."""
    rng = np.random.default_rng(1242)
    n = 6
    k, a, g = (herm(rng, n) for _ in range(3))
    a /= np.linalg.norm(a, 2)
    rho = ev(k)
    rho /= np.trace(rho)
    jump, drift, total = (np.zeros_like(k) for _ in range(3))
    for m in range(-320, 321):
        t = m / 40
        w = 1 / (40 * np.cosh(2 * np.pi * t))
        v = ev(k, 1j * t) @ a @ ev(k, -1j * t)
        x = ev(k, -.5) @ v @ ev(k, .5)
        d = x.conj().T
        q = v @ g - g @ v
        jump += w * (x @ g @ v + v @ g @ d)
        drift += w * x @ v
        total -= w * (x @ q - q @ d)
    y = ev(k, -.25) @ a @ ev(k, .25)
    diff = [np.linalg.norm(jump - y @ g @ y.conj().T),
            np.linalg.norm(drift + drift.conj().T - y @ y.conj().T),
            abs(np.trace(rho @ total))]
    # A noncommuting perturbation that couples spins and a two-level reference.
    f = herm(rng, 2 * n)
    k0 = np.kron(k, np.eye(2))
    z = k0 + np.kron(np.eye(n), herm(rng, 2)) + f
    z -= np.log(np.trace(ev(z)).real) * np.eye(2 * n)
    a0 = np.kron(a, np.eye(2))

    def at(s):
        u = s - .5 + .73j
        return ev(k0, u) @ a0 @ ev(k0, -u)

    error = ev(z) @ at(0) - at(1) @ ev(z)
    nodes, weights = np.polynomial.legendre.leggauss(24)
    for node, w in zip(nodes, weights):
        s = (node + 1) / 2
        error -= .5 * w * ev(z, 1 - s) @ (f @ at(s) - at(s) @ f) @ ev(z, s)
    diff.append(np.linalg.norm(error))
    print("jump, drift, stationarity, tilted integral", [float(x) for x in diff])
    assert max(diff) < 2.e-11


def tail(n, bias):
    """Exactly reduce the diagonal-plus-flip measurement to 2 by 2 blocks."""
    assert n % 2 == 0 and 0 < bias < 1
    p = (1 + bias) / 2
    prob = 0.
    for k in range(n + 1):
        m = 2 * k - n
        e = hypot(m, 1)
        # Measure (sum Z + X^n)/2, center by n*bias/2.
        # Stable expression for the weight of the negative eigenvalue.
        overlap = .5 / (e * (e + m)) if m >= 0 else .5 * (1 - m / e)
        if e >= bias * n / 2:
            prob += exp(log(comb(n, k)) + k*log(p) + (n-k)*log1p(-p)) * overlap
    return prob


def brute(n, m):
    x = np.array([[0., 1.], [1., 0.]])
    up = np.diag([(1 + m) / 2, (1 - m) / 2])
    flip = rho = np.array([[1.]])
    for _ in range(n):
        flip, rho = np.kron(flip, x), np.kron(rho, up)
    raw = flip + np.diag([n - 2 * i.bit_count() for i in range(2**n)])
    vals, basis = np.linalg.eigh(raw)
    q = basis[:, vals <= -n * m / 2 + 1.e-10]
    return np.trace(q.T @ rho @ q)


if __name__ == "__main__":
    generator()
    for n in (2, 4, 6, 8):
        for m in (.25, .5, .75):
            assert abs(tail(n, m) - brute(n, m)) < 1.e-12
    print("bias=1/2, n, probability, n^2 times probability")
    for n in (32, 64, 128, 256, 512, 1024):
        v = tail(n, .5)
        print(n, format(v, ".11g"), format(n*n*v, ".10g"))
    assert abs(n*n*v - 1.) < .02
