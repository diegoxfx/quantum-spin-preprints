"""Rigorous point checks via Arb balls and a uniform analytic strip.
Requires python-flint 0.9.0 (tested with Python 3.12).
Run python check_xx.py, or python check_xx.py --long for the larger table.
This code computes three entropies directly. It does not use the paper's
precision-matrix or saddle estimates to compute the conditional information.
"""
import sys
from flint import arb, arb_mat, ctx


def data(b, field, m, N):
    assert b > 0 and N > 2*m
    b, field = arb(b), arb(field)
    pi = arb.pi()
    k = (pi/b).asinh()
    strip = (pi/(2*b)).asinh()
    q = (-k).exp()
    ara = (-N*strip).exp()
    fourier_error = 2*((m-N)*strip).exp()/(1-ara)
    # On the strip the real part of exp(b cos(z)-field) is nonnegative.
    # The Fourier coefficients of its Fermi function are <= exp(-strip*|j|).
    angles = [arb(2*i)/N for i in range(N)]
    cos = [x.cos_pi() for x in angles]
    f = [1/(1+(b*v-field).exp()) for v in cos]
    cov = []
    for j in range(m+1):
        cov.append(sum(u*cos[(i*j) % N] for i, u in enumerate(f))/N
                   + arb(0, fourier_error))
    # Poisson average of log((1+cosh)/(cosh(field)+cosh)).
    # Both log arguments before division have real part >= 1.
    # On this strip the complex logarithms have modulus bounded by
    # log(2) + max(|field|, b*cosh(strip)) + pi/2, bounded further here.
    bound = ((1-q*q)/(1-q*strip.exp())**2 *
             (2*(arb(2).log()+abs(field)+b*strip.cosh())+pi))
    error = 2*bound*ara/(1-ara)
    av = arb(0)
    for x, v in zip(angles, cos):
        y = (b*v).cosh()
        av += (1-q*q)/(1+q*q-2*q*x.sin_pi())*((1+y)/(field.cosh()+y)).log()
    amp = (av/N+arb(0, error)).exp()
    return cov, k, (b*b+pi*pi).sqrt(), amp


def entropy(cov, n):
    if n == 0:
        return arb(0)
    M = arb_mat([[cov[abs(i-j)] for i in range(n)] for j in range(n)])
    values = M.eig(algorithm='rump')
    assert len(values) == n
    assert all(z.imag.contains(0) and z.real > 0 and z.real < 1 for z in values)
    return -sum(x*x.log()+(1-x)*(1-x).log() for x in [z.real for z in values])


def run(b, h, ns, prec, N):
    ctx.prec = prec
    cov, k, d, amp = data(b, h, max(ns), N)
    print("b", b, "field", h, "xi", (1/(2*k)).str(11), "amplitude", amp.str(11))
    for r in ns:
        cm = 2*entropy(cov, r)-entropy(cov, r-1)-entropy(cov, r+1)
        estimate = 2*amp*(-2*r*k).exp()/(r*d).sqrt()
        assert cm > 0 and cm.rel_accuracy_bits() > 34
        print("r", r, "conditional information", cm.str(12),
              "ratio to leading term", (cm/estimate).str(11), flush=True)


if __name__ == "__main__":
    for field in (0, 4, 8):
        run(4, field, [5, 10, 20, 40], 256, 640)
    if "--long" in sys.argv:
        for field in (0, 4, 8):
            run(4, field, [80], 448, 1152)
