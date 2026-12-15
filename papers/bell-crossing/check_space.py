"""Regression tests for root fidelity, effect completion and recovery."""
from fractions import Fraction as F

import numpy as np

rng = np.random.default_rng(162560)


def matrix(m, n):
    return rng.standard_normal((m, n))+1j*rng.standard_normal((m, n))


def posroot(h):
    v, q = np.linalg.eigh(h)
    assert v.min() >= -1e-9
    return (q*np.sqrt(np.maximum(v, 0))) @ q.conj().T


def trace_norm(h):
    return np.linalg.svd(h, compute_uv=False).sum()


for trial in range(320):
    n = 2+trial % 3
    a, b = matrix(n, 2), matrix(n, 2)
    g = []
    for j in range(2):
        m = matrix(2, 3)
        h = m@m.conj().T+.4*np.eye(2)
        g.append(h)
    f, k = map(posroot, g)
    x = a.conj().T@b
    rho, sig = a@g[0]@a.conj().T, b@g[1]@b.conj().T
    overlap = trace_norm(posroot(rho)@posroot(sig))
    np.testing.assert_allclose(overlap, trace_norm(f@x@k), rtol=1e-7, atol=3e-6)
    u, s, vh = np.linalg.svd(-f@x@k)
    w = np.vstack([np.linalg.solve(f, u), np.linalg.solve(k, vh.conj().T)])
    delta = (w*s)@w.conj().T
    assert np.linalg.eigvalsh(delta).min() > -1e-9
    cost = sum(np.trace(g[i]@delta[2*i:2*i+2,2*i:2*i+2]) for i in (0, 1))/2
    np.testing.assert_allclose(cost, sum(s), atol=1e-8)
    original = np.column_stack([a, b])
    big = original.conj().T@original+delta
    np.testing.assert_allclose(big[:2, 2:], 0, atol=1e-8)
    factor = posroot(big)
    recovery = original@np.linalg.inv(factor)
    assert np.linalg.norm(recovery, 2) <= 1+1e-8
    np.testing.assert_allclose(recovery@factor, original, atol=1e-8)

low, high = F(1414213562, 10**9), F(1414213563,10**9)
assert low**2 < 2 < high**2
for root in (low, high):
    alpha = F(901,250)/(10+4*root)
    beta = 1-root/2
    assert F(8607,100000) < 1/(4*alpha)-1 < F(8608,100000)
    assert F(6994,10000) < F(3,100)/(beta-F(1,4)) < F(6995,10000)
print("OK: 320 complex local effects, root fidelities, contractions and rational thresholds")
