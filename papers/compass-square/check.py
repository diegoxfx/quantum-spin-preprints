"""Finite checks for the compass square. Python 3.12, python-flint 0.9.0."""
from itertools import product
from flint import arb, ctx, fmpq as Q, fmpq_poly as Poly

if not __debug__:
    raise RuntimeError("Run without -O or PYTHONOPTIMIZE")

ctx.prec = 192
R = arb(2).sqrt()


def filters():
    """Contract the filters in Q[e]/(e^4+1), e = exp(i*pi/4)."""
    e = Poly([0, 1])
    modulus = e**4 + 1
    root = e - e**3
    assert root**2 % modulus == 2

    def conj(v):
        # All arguments are reduced to degrees 0 through 3.
        return Poly([v[0], -v[3], -v[2], -v[1]])

    def real(v):
        return (v + conj(v)) / 2

    A, B, s = 1579, 543, Q(1, 32)
    assert 9*A - 3*B == 12582
    u = [e**0, e**2, e**3, -e]
    lam = [conj(v)**2 % modulus for v in u]
    assert lam == [1, -1, e**2, -e**2]
    d = [root/8, e**0, 4*root]
    rows, cols = range(3), range(4)
    X = [[(d[a]*lam[j]**a/2) % modulus for j in cols] for a in rows]
    Y = [[(d[2-a]*conj(u[j])*conj(lam[j])**a/2) % modulus
          for j in cols] for a in rows]
    for matrix, norms in [(X, [s, 1, 1/s]), (Y, [1/s, 1, s])]:
        for a, b in product(rows, repeat=2):
            gram = sum(matrix[a][j]*conj(matrix[b][j]) for j in cols) % modulus
            assert gram == (norms[a] if a == b else 0)
        assert max(norms) == 32

    h = {(i, j, a, b): conj(X[a][i])*Y[b][j] % modulus
         for i, j, a, b in product(cols, cols, rows, rows)}

    def entry(i, j, k, l):
        return sum(h[i, j, a, b] * (A*conj(h[k, l, a, b]) - B*conj(h[k, l, b, a]))
                   for a, b in product(rows, repeat=2)) % modulus

    U = 1 + s + 1/s
    Z = A*U**2 - 3*B
    p, t = (A*U**2 - 9*B)/(4*Z), (A*U**2 - B)/(4*Z)
    delta = (9*B - 3*A - 2*A*s)/(2*Z)
    assert delta == Q(26272, 1762468075)
    assert sum(entry(i, j, i, j) for i, j in product(cols, repeat=2)) == Z
    assert sum(entry(i, i, i, i) for i in cols) == Z*p
    assert sum(entry(i, i ^ 1, i, i ^ 1) for i in cols) == Z*t
    assert p + 3*t == 1
    K = ((1, 1), (-1, 1))
    z, w = Poly([]), Poly([])
    for i, j in product(range(2), repeat=2):
        k = 2 + j
        z += K[i][j]*real(entry(i, i, k, k))
        w += K[i][j]*real(entry(i, k, k, i))
    assert z == root*(A*(s**2 + s**-2 - 1) - B)/8
    assert w*root % modulus == Z*(p + delta)
    # The two coefficients have the form a*(e-e^3). Pass only a to Arb.
    assert z == z[1]*root and w == w[1]*root
    pf = Z/(32**2 * 12582)
    print("Exact filter coordinates verified, success probability", pf)
    return p, t, R*arb(z[1]/Z), R*arb(w[1]/Z), delta, pf


def regions():
    """Check the uniform bounds used in both rows of Theorem 4.1."""
    p, t, z, w, delta, pf = filters()
    assert 0 < p < Q(1, 4) and 0 < t < Q(251, 1000)
    assert 0 < z < arb(".166") and arb(".176") < w < arb(".177")
    assert 0 < pf < 1 and (2 + 2*R)*arb(pf) > arb(".6")
    # V <= vmax implies t_thermal < 1. The y-x bound decreases with V.
    vmax = arb("2.000041")
    assert vmax < R.cosh()
    assert 1/(R*(vmax + (vmax**2 - 1).sqrt())) > arb(".18")
    assert (1/arb(1).tanh() - 1)/R > arb(".22")
    # Lower bounds for Q_0/2-w, w-z and w+z respectively.
    assert arb(".22") - arb(".6")*arb(".251") > 0
    assert arb(".18") - arb(".6")*arb(".177") > 0
    assert 1/R - arb(".6")*(arb(".177") + arb(".166")) > arb(".5013")

    # Row 1 always has P_0 < 2T_0. Row 2 can cross that boundary.
    for cap, alpha, gap in [(Q(1849, 1000), Q(3, 5), Q(89, 10**7)),
                            (Q(2000041, 10**6), Q(3, 10000), Q(1, 10**9))]:
        T = 1 - alpha*t
        assert 0 < 1 - alpha*p <= cap - alpha*p < 3*T and T > 0
        cmin = alpha*delta - gap
        assert cmin > 0
        excess = cap - alpha*p - 2*T
        if cap < 2:
            assert excess < 0
        else:
            assert excess > 0 and 4*T - alpha*delta > Q(399, 100)
            lhs, rhs = cmin*Q(399, 100), excess**2
            assert lhs > rhs
            print("Row 2 slack relative to RHS", arb(lhs/rhs - 1).str(12))
    print("Both uniform region bounds verified")


def thermal(kappa, time):
    k, t = arb(kappa), arb(time)
    e = (2*k*t).exp()
    return (R*t).cosh(), (R*t).sinh()/R, e*t.cosh(), e*t.sinh()


def table():
    rows = [
        ("1.1", "2.475 .020 .567 .062 .854"),
        ("1.4", "3.690 -.068 .490 1.681 .967"),
        ("1.9", "7.378 .113 .203 13.631 1.078"),
        ("2.2", "11.247 .606 -.210 36.117 1.116"),
    ]
    for time, row in rows:
        V, x, b, y = thermal(".119", time)
        values = (V, V - R*y, b - x, y**2 - 2*(V - 1), 2*(x + y)/(V + 1 + 2*b))
        for value, target in zip(values, row.split(), strict=True):
            assert abs(value - arb(target)) < arb(".001")
    print("All 20 table entries verified (V - sqrt(2)*y is minus delta)")


def crossings():
    V, _, _, y = thermal(".18", ".83094")
    assert V < arb("1.774") and arb("7.49e-6") < R*y - V < arb("7.50e-6")
    k = ".14886"
    vl, _, bl, yl = thermal(k, ".93124639")
    vh, xh, _, yh = thermal(k, ".93124640")
    lo, hi = R*yl - vl, R*yh - vh
    assert lo < 0 < hi < arb("1e-9")
    # x,V,b,y increase. This bounds the derivative on the entire bracket.
    assert 2 < vl < vh < arb("2.000041")
    assert bl > xh and R*(2*arb(k)*yl + bl) - 2*xh > 0
    print("Example and crossing verified, endpoint gaps", lo.str(12), hi.str(12))


if __name__ == "__main__":
    table()
    regions()
    crossings()
    print("PASS")
