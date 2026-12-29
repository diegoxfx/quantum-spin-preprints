"""Numerical consistency checks for bell-dispersion. Requires NumPy."""

import numpy as np
from numpy.linalg import det, norm, solve
from math import log, cosh, exp

if not __debug__:
    raise RuntimeError("Run without -O.")

rng = np.random.default_rng(101646)
I = np.eye(4)
F = np.array([np.eye(2), [[0, 1j], [1j, 0]], [[0, 1], [-1, 0]],
              [[1j, 0], [0, -1j]]], complex)
J = F[2]


def mat(x):
    return np.einsum("k,kij->ij", x, F)


def vec(X):
    return np.einsum("kij,ij->k", F.conj(), X) / 2


def action(A, B):
    return np.stack([vec(A @ E @ B) for E in F], axis=1)


def random_sl(flat=False):
    a, b = rng.normal(size=(2, 4))
    t = 0 if flat else rng.uniform(-.55, .55)
    return mat(a/norm(a)) @ np.diag([exp(t), exp(-t)]) @ mat(b/norm(b))


def reduce(H, x):
    # Minimize (x + w + i z)* H (x + w + i z) + z'z over real z.
    def value(w):
        b = (H @ (x+w)).imag
        z = solve(H.real+I, -b)
        v = x + w + 1j*z
        return np.vdot(v, H @ v).real + z @ z
    a = value(0)
    g = np.array([(value(e)-value(-e))/4 for e in I])
    w = rng.normal(size=4)
    check(value(w), a + 2*g @ w + w @ w)
    return a, g

worst = 0.0

def check(x, y, tol=1e-8):
    global worst
    error = norm(x-y)/max(1, norm(x), norm(y))
    worst = max(worst, error)
    assert error < tol, (error, x, y)


def sample(i):
    # Build real physical matching equations in complex matrices.
    A, B = random_sl(), random_sl()
    Y = random_sl(i % 5 == 0)
    t, theta = exp(rng.uniform(-1, 1)), rng.uniform(-np.pi, np.pi)
    if i % 7 == 0:
        theta = 0.
    U = t*np.exp(1j*theta)*Y
    D = -U @ B @ J
    C = -J @ A @ U
    M = -A @ U @ B
    N = C @ np.linalg.inv(U) @ D
    check(N, det(M)*np.linalg.inv(M).T)
    out = np.einsum('ab,cd->abcd', M, N) + np.einsum('ad,cb->abcd', A@D, C@B)
    check(out, det(M)*np.einsum('ac,bd->abcd', np.eye(2), np.eye(2)))
    S = np.eye(2) if i % 3 == 0 else random_sl()
    T = np.eye(2) if i % 3 == 0 else random_sl()
    q = vec(S @ Y @ T)
    O = action(A @ np.linalg.inv(S), np.linalg.inv(T) @ B)
    G = O.conj().T @ O
    W = 2*np.outer(q, q)-I
    V = (O @ W).conj()
    K = V.conj().T @ V
    P, Q = S @ D @ D.conj().T @ S.conj().T, T.conj().T @ C.conj().T @ C @ T
    check(K, action(P, Q) / np.sqrt(abs(det(P)*det(Q))))
    check(q @ q, 1.)

    zeta = np.exp(1j*theta)
    r0, r1 = reduce(G, t*zeta*q)
    l0, l1 = reduce(K, zeta*q.conj()/t)
    yr = np.real(q)
    yi = np.imag(q)
    R = O.real
    b = O @ q
    g = solve(R, (zeta*b).real)
    f = solve(R.T, (zeta*q).imag)
    d = 2*yr @ solve(R, b.real) - 1
    a = np.arcsinh(norm(yi))
    w = (g @ g) / d
    check(r1, t*g)
    check(l1, g/(d*t))
    check(r0-r1@r1, t*t*(f @ f)/2)
    check(l0-l1@l1, (f @ f)/(2*d*d*t*t))
    check(g @ g + f @ f, d)
    score = r0 + l0 + 2*(r1 @ l1)
    check(score, (1+w)*cosh(log(d*t*t))+2*w)
    assert -a-1e-9 <= log(d)/2 <= a+1e-9
    assert w >= (np.cos(theta)*cosh(log(d)/2)/cosh(a))**2-1e-8
    y = S @ U @ T
    loss = (norm(y)**2/2 - det(y).real) / (norm(y)**2/2 + abs(det(y)))
    check(loss, 1.0 - (np.cos(theta)/cosh(a))**2)
    assert score >= 4 - 3*loss - 1e-8


for j in range(1500):
    sample(j)
print(f"PASS: 1500 physical answers and transformed forms, worst residual {worst:.3g}")
