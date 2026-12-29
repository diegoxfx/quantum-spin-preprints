"""Optional checks of the analytic price obstruction and the SEP prefix.

Use Python 3 and NumPy, with assertions enabled. The four scalar payments
are evaluated as fractions. Full effect identities are numerical checks.
"""
from fractions import Fraction as Q
from itertools import product
import numpy as np


def mixed():
    x = Q(4, 23)
    assert (1+x)/(2*(2+x)) == Q(27, 100)
    assert x/(2+x) == Q(2, 25)
    assert 2*x/(2+x) == 8*Q(27, 100)-2 == Q(4, 25)
    y, g, k = Q(119, 169), Q(2, 3), Q(2, 5)
    assert y*y+Q(120, 169)**2 == 1
    assert g+g*g*y*y/(2*(1-g)) <= 1

    def mean(t, a, b):
        assert a > 0 and b > 0
        return 2*a*b/((1-t)*a+(1+t)*b)

    for v, t, x, z, b, p1, p2 in [
        (0, Q(-1, 120), Q(34, 60), Q(35, 60), Q(119, 207), 574879, 420851),
        (y, Q(1, 300), Q(27, 50), Q(10349, 20000), Q(53654, 10**5), 536540, 466187)
    ]:
        first = min(mean(v, x, z), b)
        second = min(mean(v, 1+2*t-x, 1-b), mean(-v, 1-z, 1-b))
        assert first >= Q(p1, 10**6) and second >= Q(p2, 10**6)
        print("Payable:", p1, p2, "in millionths")
    gain = Q(995730, 10**6)-1+g/k*(Q(1002727, 10**6)-1)
    assert gain == Q(11, 40000)
    assert gain/(1+g/k) == Q(33, 320000)
    print("Mixed loss and root gaps:", gain, gain/(1+g/k))


I = np.eye(2)
Z = np.diag([1., -1.])
X = I[::-1]
ps = [I, X, Z, X@Z]
O = np.zeros_like(I)
tol = 1.e-12


def block(p, x, q):
    return np.block([[p, x], [x.T.conj(), q]])


def tensor(a, b, c):
    return np.kron(a, np.kron(b, c))


def twirl(seed):
    """Average over cube roots and the 64 triples of real Paulis."""
    phased = np.zeros((64, 64), dtype=complex)
    phase = np.exp(2j*np.pi/3)
    for i, j in product(range(3), repeat=2):
        diag = tensor(*(np.r_[1., 1., z, z] for z in
                        (phase**i, phase**j, phase**(-i-j))))
        phased += diag[:, None]*seed*diag[None, :].conj()/9
    out = np.zeros_like(phased)
    for w in product(ps, repeat=3):
        u = tensor(*(block(w[i], O, w[(i+1) % 3]) for i in range(3)))
        ix = abs(u).argmax(axis=1)
        sign = u[np.arange(64), ix]
        out += np.outer(sign, sign)*phased[np.ix_(ix, ix)]/64
    return out


def check(scales, a, lam):
    x = np.prod(scales)
    keep = tensor(*(block(I, -v*I, I) for v in scales))
    if a is None:
        reject = np.zeros_like(keep)
        for j in (0, 1):
            v = np.sqrt(2)*np.r_[I[0], I[j]]
            reject += tensor(*([np.outer(v, v)]*3))/2
        ell = 2
    else:
        p = I+a*Z
        reject = np.zeros_like(keep)
        for e, weight in [(block(p, p, p), 1), (block(I+Z, O, I-Z), a*a)]:
            e = (1-lam)*np.eye(4)+lam*e
            assert np.linalg.eigvalsh(e).min() >= -tol
            assert np.linalg.norm(e-np.eye(4), 2) <= 1+2*a+tol
            reject += weight*tensor(e, e, e)/(1+a*a)
        ell = lam**3*(1+3*a*a)/(1+a*a)
    q = x/(ell+x)
    residual = abs(twirl((1-q)*keep+q*reject)-np.eye(64)).max()
    assert residual < tol
    value = sum(np.prod((1+np.array(t)*scales)/2)
                for t in product([-1, 1], repeat=3) if np.prod(t) == 1)
    assert abs(2*(1-q)*value - ell*(1+x)/(ell+x)) < tol
    if a is None:
        d = 1-(1-q)*(1-x/2)
        assert abs(2*(1-q)*value-1-d/2) < tol
    return residual


if __name__ == "__main__":
    mixed()
    errors = [check(np.asarray(s), a, lam)
              for s in [(1., 1., 1.), (0., .6, 1.), (.25, .5, .75), (.1,)*3]
              for a, lam in [(None, 1.), (.01, .99999), (.1, 1.), (.5, .96), (1., 1.)]]
    print("20 full product-operator identities and local hit probabilities passed")
    print("Largest operator entry discrepancy: %.3g" % max(errors))
