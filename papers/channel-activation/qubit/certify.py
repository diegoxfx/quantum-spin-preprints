"""Certified qubit witnesses, dependencies python-flint and mpmath."""
from flint import arb, acb, acb_mat, ctx
import mpmath as mp

if not __debug__:
    raise RuntimeError("Run without -O to check all interval requirements.")
ctx.prec = 256
mp.mp.dps = 60
i = acb(0, 1)
z = (1 + i) / arb(2).sqrt()
S = (5, 8, 3, 7, 2, 11)
P = [acb_mat(m) for m in (
    [[1, 0], [0, 1]], [[0, 1], [1, 0]],
    [[0, -i], [i, 0]], [[1, 0], [0, -1]])]


def kron(a, b):
    n, m = a.nrows(), b.nrows()
    return acb_mat([[a[x//m, y//m]*b[x%m, y%m] for y in range(n*m)]
                    for x in range(n*m)])


def adj(a):
    return a.conjugate().transpose()


W = kron(P[0], kron(P[1]+P[3], P[1]+P[3]))/2


def letter(s, r, h, a, b):
    r, h, a, b = map(arb, (r, h, a, b))
    c = b*r*h/(1-r)
    u = acb_mat(8, 4)
    for j, k, v in zip(range(4), (1, 2, 4, 7), (a, i*a, -i*b, -b)):
        u[k, j], u[7-k, j] = 1, v
    u[5, 0], u[6, 1] = s*c*z, -s*c*z
    u = W*u
    m = acb_mat(4, 4)
    m[0, 0] = m[1, 1] = 1-r
    m[2, 2] = m[3, 3] = r
    m[2, 3], m[3, 2] = s*h*r*z, s*h*r*z.conjugate()
    return u*m*adj(u)/(2*((1-r)*(1+a*a+c*c)+r*(1+b*b)))


def isometry(t):
    labels = S if t == 1 else range(16)
    ops = [kron(kron(P[j//4], P[j%4]), P[0]) *
           ((1-t)/16 + (t/6 if j in S else 0)).sqrt() for j in labels]
    # Row order E,B,C
    return acb_mat([[op[x, y] for y in range(8)] for op in ops for x in range(8)])


def spectrum(rho):
    n = rho.nrows()

    def scalar(x):
        return mp.mpc(x.real.mid().str(65, radius=False),
                      x.imag.mid().str(65, radius=False))

    M = mp.matrix([[scalar(rho[j,k]) for k in range(n)] for j in range(n)])
    d, Q = mp.eighe(M)
    U = acb_mat([[acb(str(Q[j,k].real), str(Q[j,k].imag))
                  for k in range(n)] for j in range(n)])
    D, I = acb_mat(n,n), acb_mat(n,n)
    for j in range(n):
        D[j,j], I[j,j] = acb(str(d[j])), 1
        assert abs(D[j,j]) < 2
    # ||A|| <= n max_ij |Aij|. For polar factor V, ||U-V||<=||U*U-I||.
    for A in (rho-U*D*adj(U), adj(U)*U-I):
        assert all(n*abs(x) < arb("1e-45") for x in A.entries())
    return [D[j,j].real + arb(0, "1e-43") for j in range(n)]


def entropy(rho):
    assert rho.trace().contains(1)
    total = arb(0)
    for y in spectrum(rho):
        if y > 0:
            total -= y*y.log()
        else:
            # Physical spectra are nonnegative and -x ln x increases up to 1/e.
            assert abs(y) < arb('1e-32')
            total += arb(0, '1e-29')
    return total/arb(2).log()


def info(rho, L):
    out = L*rho*adj(L)
    n = L.nrows()//8
    bc = acb_mat([[sum(out[8*k+x, 8*k+y] for k in range(n))
                   for y in range(8)] for x in range(8)])
    ec = acb_mat([[sum(out[8*(x//2)+2*k+x%2, 8*(y//2)+2*k+y%2]
                       for k in range(4)) for y in range(2*n)] for x in range(2*n)])
    return entropy(bc), entropy(ec)


def witness(t, params, positive=True):
    L = isometry(arb(t))
    u, v = (letter(s, *params) for s in (1, -1))
    diff = u-v
    for x in range(4):
        for y in range(4):
            assert sum(diff[2*x+k, 2*y+k] for k in range(2)).contains(0)
    ib, ie = (avg-(first+second)/2 for avg, first, second in
              zip(*(info(x, L) for x in ((u+v)/2, u, v))))
    rate = (ib-ie)/2
    print(t, 'IB', ib.str(20), 'IE', ie.str(20), 'rate', rate.str(20))
    assert (rate > 0) if positive else (rate < 0)
    return rate


if __name__ == '__main__':
    fixed = ('.2', 1, 0, 0)
    diagonal = ('.05506', '.62276', 0, 0)
    coherent = ('.04846', '.408', '.26095', '.10777')
    rate = witness(1, fixed)
    assert rate > arb('.01333840092')
    assert witness('.9820074847508', fixed, False) < arb('-1.37e-15')
    assert witness('.9820074847509', fixed) > arb('5.46e-14')
    assert witness('.974109', diagonal)>arb('1.87e-8')
    assert witness('.97316', coherent)>arb('2.90e-8')
