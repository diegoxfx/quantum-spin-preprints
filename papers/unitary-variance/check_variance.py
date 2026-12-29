"""Exact variance tests. Python 3.10 or later."""
from fractions import Fraction as F
from itertools import product
from random import Random


def point(k, h):
    """Rational point on the circle."""
    return F(k*k-h*h, k*k+h*h), F(2*k*h, k*k+h*h)


def mul(a, b):
    x, y = a
    z, t = b
    return x*z-y*t, x*t+y*z


def conj(a):
    return a[0], -a[1]


def scale(t, a):
    return t*a[0], t*a[1]


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def norm2(a):
    return dot(a, a)


def check_data(data, weights, c, f, p, q):
    # data = [(alpha, beta, exp(i phi), exp(i psi), exp(i omega)), ...]
    n = len(data)
    ix = range(n)
    prob = [F(w, sum(weights)) for w in weights]

    def avg(seq):
        return sum(t*u for t, u in zip(prob, seq, strict=True))

    def mean(seq):
        return tuple(avg(z[j] for z in seq) for j in (0, 1))

    def var(seq):
        return avg(norm2(z) for z in seq)-norm2(mean(seq))

    def times(h, seq):
        return [scale(t, z) for t, z in zip(h, seq, strict=True)]

    def entries(a, b, g, h, k):
        assert a*a+b*b == 1 and norm2(g) == norm2(h) == norm2(k) == 1
        return (scale(a, g), scale(b, k),
                scale(-b, mul(mul(g, h), conj(k))), scale(a, h))

    u = list(zip(*(entries(*row) for row in data)))
    r = list(map(var, u))
    T = sum(r)
    if not T:
        return False
    delta = (r[0]*r[3]-r[1]*r[2])/T

    # Square the diagonal estimate only if its remaining term is positive.
    def check_lemma(g):
        v1 = var(times(g, u[0]))
        v2 = var(times([1-t for t in g], u[3]))
        assert min(v1, v2) >= 0 and max(0, delta-v1-v2)**2 <= 4*v1*v2

    check_lemma(f)
    P = [F(t)*T/sum(p[j//2]*r[j] for j in range(4)) for t in p]
    Q = [F(t)*T/sum(q[j%2]*r[j] for j in range(4)) for t in q]
    h = [a*b for a in P for b in Q]
    if h[0] != h[3]:
        check_lemma([(h[0]-t)/(h[0]-h[3]) for t in c])
    V = N = F(0)
    losses = []
    for w, z in zip(h, u):
        y = times(c, z)
        V += var(y)/w
        N += avg(dot(z[i], y[i]) for i in ix)-dot(mean(z), mean(y))
        losses.append(var(times([t-w for t in c], z))/w)
    paid = (P[0]-P[1])*(Q[0]-Q[1])*delta
    assert V-2*N+T == sum(losses)-paid
    assert losses[0]+losses[3] >= paid
    assert N*N <= T*V

    # Check the phase identities in the displayed frames.
    a2 = [t[0]*t[0] for t in data]
    det = [mul(t[2], t[3]) for t in data]
    Z = [(1+v[0])/2 for v in det]
    mu = avg(Z)
    y1, y2 = norm2(mean(u[1])), norm2(mean(u[2]))
    s = avg(t[2][1]**2 for t in data)
    t = avg(t[3][1]**2 for t in data)
    rational_C = s == t or not s*t
    if rational_C:
        C = avg(row[2][0]*row[3][0] for row in data)+(s if s == t else 0)
        pp, qq = (1+C)/2, (1-C)/2
        assert pp >= mu
        rational_C = bool(pp and qq)
    if rational_C:
        X, Y = mean(u[0])[0], mean(u[3])[0]
        K = (X+Y)**2/(4*pp)+(X-Y)**2/(4*qq)
        J = X*Y-C*K
        assert J*J == (K-X*X)*(K-Y*Y)
        assert K <= avg(a2) and K+y1 <= 1 and K+y2 <= 1
        if J > 0:
            assert (1-K-y1)*(1-K-y2) >= J*J
    for rr, ss, lam in ((F(1), F(0), F(0)), (F(9,25), F(16,25), F(24,25)),
                        (F(1,2), F(1,2), F(1)), (F(0), F(1), F(0))):
        d = [1+lam*(v-mu) for v in Z]
        w = avg(1/v for v in d)
        z = mean(times([1/v for v in d], det))
        assert w <= 2 and 1-w+rr*ss*(w*w-norm2(z)) >= 0
        assert rr*y1+ss*y2 <= avg(d[i]*(1-a2[i]) for i in ix)
        if rational_C:
            assert K+lam*J <= avg(d[i]*a2[i] for i in ix)
    return True


def examples():
    """Compute the variance ratio from finite laws, in full traces."""
    def ratio(law, weights):
        d = len(weights)
        entries = list(product(range(d), repeat=2))
        assert sum(p for p, _, _ in law) == 1
        for p, u, c in law:
            assert p > 0
            for i, j in entries:
                assert sum(u.get((i, k), 0)*u.get((j, k), 0)
                           for k in range(d)) == int(i == j)
        T = N = a = b = v = F(0)
        for i, j in entries:
            x = sum(p*u.get((i, j), 0) for p, u, c in law)
            y = sum(p*c*u.get((i, j), 0) for p, u, c in law)
            for p, u, c in law:
                r, w = u.get((i, j), 0)-x, c*u.get((i, j), 0)-y
                T += p*r*r
                N += p*r*w
                a += p*r*r*weights[i]
                b += p*r*r*weights[j]
                v += p*w*w/(weights[i]*weights[j])
        return T*N*N/(a*b*v)

    for d in (2, 3, 4, 6, 9, 12):
        def diag(a, b):
            return {(i, i): a if i == 0 else b for i in range(d)}

        e = F(1, 20)
        x = e**2
        value = ratio([(x, diag(-1, 1), 1), (e, diag(1, -1), -1),
                       (1-e-x, diag(1, 1), 1)], [1]+[x]*(d-1))
        if d == 3:
            assert value == F(311159, 211071)
        if d >= 3:
            assert value > 1
        swap = {(0, 1): 1, (1, 0): 1}
        swap.update({(i, i): -1 for i in range(2, d)})
        for k in (3, 10, 31, 1000):
            p = F(1, k**4)
            value = ratio([((1-p)/2, diag(-1, 1), 0),
                           ((1-p)/2, diag(1, 1), 0), (p, swap, 1)],
                          [1, 1/(2*p)]+[k**3]*(d-2))
            T = 1-p**2+(4*d-6)*p*(1-p)
            N = 2*(d-1)*p*(1-p)
            a = 1-p*p+1-p+4*F(d-2, k)*(1-p)
            v = p*(1-p)*(4*p+F(d-2, k**6))
            assert value == T*N*N/(a*a*v)
    # The Frobenius-unit filler example
    s = F(1, 4)
    assert (16*F(1, 2)+1)/9 == 1
    assert s*(1-s)*F(4, 3) == F(1, 4)
    assert s*s/(s*(1-s)*F(4, 3)) > F(1, 4)**2/F(1, 2)
    print("30 higher-order and sign examples, 1 filler example checked")


def main():
    examples()
    rng = Random(2901)
    circles = sorted({point(i, j) for i, j in product(range(-3, 4), repeat=2) if i or j})
    angles = [p for p in circles if min(p) >= 0]
    laws = 0
    for k in range(600):
        n = rng.randrange(2, 9)
        data = []
        for _ in range(n):
            a, b = rng.choice(angles)
            phi, psi, omega = rng.choices(circles, k=3)
            if k % 3 == 0:
                psi = rng.choice((F(1), F(-1))), F(0)
            elif k % 3 == 1:
                psi = (rng.choice((1,-1))*phi[0], rng.choice((1,-1))*phi[1])
            data.append((a, b, phi, psi, omega))
        weights = rng.choices(range(1, 6), k=n)
        c = [F(rng.randrange(-7, 8), rng.randrange(1, 8)) for _ in data]
        f = [F(rng.randrange(-7, 8), rng.randrange(1, 8)) for _ in data]
        p, q = (sorted(rng.choices(range(1, 11), k=2), reverse=True) for _ in (1, 2))
        laws += check_data(data, weights, c, f, p, q)

    # Sharp examples for the diagonal lemma with both determinant signs.
    # The two atoms have different diagonal magnitudes.
    for (a, b), (g, h) in product(angles, repeat=2):
        if not a*g or a == g:
            continue
        plus, minus = (F(1), F(0)), (F(-1), F(0))
        data = [(a, b, plus, plus, plus), (g, h, plus, minus, plus)]
        f = [(a+g)/(2*a), (a+g)/(2*g)]
        assert a*f[0] == g*f[1] and a*(1-f[0]) == -g*(1-f[1])
        assert (a-g)**2*(a+g)**2 == (b-h)**2*(b+h)**2
        laws += check_data(data, [2, 3], [1, -1], f, [2, 1], [5, 3])
    print(f"{laws} rational distributions checked")


if __name__ == "__main__":
    main()
