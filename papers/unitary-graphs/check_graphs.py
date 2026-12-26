"""Exact checks for the three-site unitary graph game.

Run python -B check_graphs.py with Python 3.9+ and the five JSON files.
Only the standard library is used. All arithmetic is integer or rational.
"""

import json
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O or PYTHONOPTIMIZE. Assertions are required.")


# 1. Linear functionals on products of three Hermitian matrices.

T_LABELS = ("t0ss", "t1ss", "t2ss", "t01d", "t02d", "t10d", "t12d", "t20d", "t21d")
G_LABELS = ("g0", "g1", "g2", "g3")
# Unrestricted crossing site (None if all diagonal), denominator,
# numerators of t in units of 1/10000, lower bound for every g, row count.
CASES = {
    "unified_a": (0, 200000, (0, 760, 760, 0, 0, 290, 240, 290, 240), F(1, 1000), 295),
    "unified_h": (None, 200000, (450, 450, 450, 450, 450, 0, 120, 0, 120), F(1, 1000), 303),
    "oblique_h": (1, 2000000, (530, 4, 530, 530, 530, 0, 4, 0, 220), F(1, 50000), 315),
    "near_a": (0, 200000, (0, 790, 790, 0, 0, 190, 250, 190, 250), F(1, 10000), 295),
    "near_h": (1, 100000, (440, 30, 1150, 260, 420, 0, 30, 0, 290), F(1, 10000), 315),
}


def triangle(n):
    """Upper triangular entries by columns, including the diagonal."""
    return [(i, j) for j in range(n) for i in range(j + 1)]


def positive_definite(n, entries):
    """Check the unscaled symmetric matrix by exact Schur complements."""
    matrix = [[None] * n for _ in range(n)]
    assert len(entries) == n * (n + 1) // 2
    for (i, j), x in zip(triangle(n), entries):
        matrix[i][j] = matrix[j][i] = F(x)
    for i in range(n):
        assert matrix[i][i] > 0
        for j, k in product(range(i + 1, n), repeat=2):
            matrix[j][k] -= matrix[j][i] * matrix[i][k] / matrix[i][i]


def character(word, signs):
    """Exponents of the three independent second-coordinate phases."""
    assert len(word) == 3 and all(c in "truv" for c in word)
    powers = [0, 0, 0]
    for i, letter in enumerate(word):
        if letter in "uv":
            powers[(i + int(letter == "v")) % 3] += signs[i]
    return tuple(powers)


def block_terms(signs, words):
    """One list of signed matrix elements per independent Gram entry."""
    assert len(signs) == 3 and all(type(s) is int and abs(s) == 1 for s in signs)
    vectors = [w.split("-") for w in words]
    assert all(1 <= len(v) <= 2 for v in vectors)
    assert len({character(w, signs) for v in vectors for w in v}) == 1
    for i, j in triangle(len(vectors)):
        terms = []
        for a, left in enumerate(vectors[i]):
            for b, right in enumerate(vectors[j]):
                indices = []
                for ltr, rtr, sign in zip(left, right, signs):
                    l, r = "truv".index(ltr), "truv".index(rtr)
                    indices.append((l, r) if sign == 1 else (r, l))
                # Compute twice the price, pairing conjugate off-diagonals.
                terms.append(((2 if i == j else 4) * (-1)**(a + b), *indices))
        yield terms


# Gaussian integers are pairs (real part, imaginary part).
def add(z, w):
    return z[0] + w[0], z[1] + w[1]


def mul(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def neg(z):
    return -z[0], -z[1]


def conj(z):
    return z[0], -z[1]


def real_product(z, w, v):
    a, b = mul(z, w)
    return a * v[0] - b * v[1]


def price_row(matrices, table):
    A, B, C = matrices
    return [sum(k * real_product(A[a][b], B[c][d], C[e][f])
                for k, (a, b), (c, d), (e, f) in terms)
            for terms in table]


def basis(unrestricted):
    """Hermitian generators in t,r,u,v order, without trace constraints."""
    def zero():
        return [[(0, 0)] * 4 for _ in range(4)]

    for i in range(4):
        m = zero()
        m[i][i] = (1, 0)
        yield m
    for i, j in combinations(range(4), 2):
        if not unrestricted and i == 0 and j >= 2:
            continue
        for z in ((1, 0), (0, 1)):
            m = zero()
            m[i][j], m[j][i] = z, conj(z)
            if not unrestricted and i == 1:
                # A diagonal crossing imposes M_tu=-M_ru and M_tv=M_rv.
                m[0][j] = neg(z) if j == 2 else z
                m[j][0] = conj(m[0][j])
            yield m


def input_identity(matrices):
    """Twice the base value and coefficients moved to the left side."""
    s = [m[1][1][0] for m in matrices]
    D = [m[2][2][0] + m[3][3][0] for m in matrices]
    base = prod(s[i] + D[i] for i in range(3))
    base -= 8 * real_product(*(m[2][3] for m in matrices))
    coeff = {"g3": 2 * prod(s)}
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        # Homogeneous version of 4(a_i - 1) for trace-four effects.
        delta = matrices[i][0][0][0] - 2 * D[i] - 3 * s[i]
        coeff[f"g{i}"] = 2 * D[i] * s[j] * s[k]
        coeff[f"t{i}ss"] = -2 * delta * s[j] * s[k]
        coeff[f"t{i}{j}d"] = -2 * delta * s[j] * D[k]
        coeff[f"t{i}{k}d"] = -2 * delta * s[k] * D[j]
    return base, coeff


# 2. Payoff on hits. A triple (z,w,n) encodes the first row (z,w)/n
# of an SU(2) matrix, with second row (-conj(w),conj(z))/n.
def sphere_points():
    """Four pairs of poles and six points determining all mixed quadratics."""
    for i in range(4):
        for sign in (-1, 1):
            v = [0] * 4
            v[i] = sign
            yield tuple(v[:2]), tuple(v[2:]), 1
    for i, j in combinations(range(4), 2):
        v = [0] * 4
        v[i], v[j] = 3, 4
        yield tuple(v[:2]), tuple(v[2:]), 5


def third_unitary(U, V):
    """Return minus the adjoint of UV."""
    z, w, n = U
    u, v, m = V
    a = add(mul(z, u), neg(mul(w, conj(v))))
    b = add(mul(z, v), mul(w, conj(u)))
    return neg(conj(a)), b, n * m


def graph(U):
    """Return 2n times the matrix of a flat unitary graph in t,r,u,v order."""
    z, w, n = U
    x, y = z
    return [[(2*(n+x), 0), (0, 2*y), neg(w), w],
            [(0, -2*y), (2*(n-x), 0), neg(w), neg(w)],
            [neg(conj(w)), neg(conj(w)), (n, 0), conj(z)],
            [conj(w), neg(conj(w)), z, (n, 0)]]


def payoff_vector(U, V):
    """Return 2nm times the 22-component vector Q."""
    (z, w, n), (u, v, m) = U, V
    x, y = (n, *z, *w), (m, *u, *v)
    return [(n - x[1]) * (m - y[1])] + [
        2 * x[i] * y[j] for i, j in product(range(5), repeat=2) if i >= 2 or j >= 2
    ]


def verify_price(name):
    free, den, t, g_min, expected_rows = CASES[name]
    data = json.loads(Path(__file__).with_name(name + ".json").read_text(encoding="utf8"))
    blocks, labels, x = data["blocks"], data["names"], data["x"]
    assert type(data["den"]) is int and data["den"] == den
    assert all(type(a) is int for a in x)
    assert len(set(labels)) == len(labels)
    assert set(G_LABELS) <= set(labels) <= set(G_LABELS + T_LABELS)
    table = []
    for signs, words in blocks:
        start = len(table)
        table.extend(block_terms(signs, words))
        positive_definite(len(words), x[start:len(table)])
    rank = sum(len(words) for _, words in blocks)
    assert len(blocks) == 53 and rank == (120 if free == 0 else 124)
    n = len(table)
    tri = triangle(22)
    assert len(x) == n + len(labels) + len(tri)
    gram, params, Z = x[:n], x[n:-len(tri)], x[-len(tri):]
    positive_definite(22, Z)
    c = dict(zip(labels, (F(a, den) for a in params)))
    assert tuple(10000 * c.get(k, 0) for k in T_LABELS) == t
    assert min(c[k] for k in G_LABELS) >= g_min

    rows = 0
    for matrices in product(*(basis(i == free) for i in range(3))):
        base, coeff = input_identity(matrices)
        row = price_row(matrices, table) + [coeff[k] for k in labels]
        assert sum(a * b for a, b in zip(gram + params, row)) == den * base
        rows += int(bool(base) or any(row))

    for U, V in product(sphere_points(), repeat=2):
        matrices = [graph(W) for W in (U, V, third_unitary(U, V))]
        row = price_row(matrices, table)
        q = payoff_vector(U, V)
        # Twice the price on the scaled matrices equals 16(nm)^2 P.
        # P = 2 + Q^T Z Q, with the common JSON denominator cleared.
        rhs = 32 * (U[2] * V[2])**2 * den
        rhs += sum((4 if i == j else 8) * q[i] * q[j] * a for (i, j), a in zip(tri, Z))
        assert sum(a * b for a, b in zip(gram, row)) == rhs
        rows += 1
    assert rows == expected_rows
    print(f"{name}: denominator {den}, 53 blocks of total rank {rank}, "
          f"payoff rank 22, {rows} nonzero equations")
    return c


# 3. Bernstein certificate for the gradient bound at H <= 1/25.
# The grid entry (i,j,k) occupies slot i + 4*j + 16*k.
STRIDES = (1, 4, 16)
LINES = [[(i, i+h, i+2*h, i+3*h) for i in range(64) if i // h % 4 == 0]
         for h in STRIDES]
K = F(23, 2)


def polynomial_values(a):
    """Five constraints, three permissible subtractions, then P_1,P_2,P_3."""
    A, B, C = sum(a), sum(x*y for x, y in combinations(a, 2)), prod(a)
    t = [A - x for x in a]
    r = [2 + x for x in a]
    L = [(1 + a[(i+1) % 3]) * (1 + a[(i+2) % 3]) for i in range(3)]
    Z = [L[i] * r[i] + 4 + t[i] for i in range(3)]
    weights = [(L[i] * Z[i] + sum(Z) - Z[i]) / r[i] for i in range(3)]
    T = [2 * t[i] - 2 + a[i] for i in range(3)]
    out = [2*C - (A-2)**2, 2*A - 3, *T]
    out.extend(F(65, 4) * prod(r) * x for x in T)
    for m in range(1, 4):
        penalty = sum((weights[i] - K*t[i]) * a[i] * (2-a[i]) for i in range(m))
        out.append(prod(r) * (K * (A*B + 3*C) - penalty))
    return out


def bernstein_coefficients():
    """Interpolate cubics at 0, 2/3, 4/3, 2 along each axis."""
    grid = [polynomial_values([F(2 * (i // h % 4), 3) for h in STRIDES]) for i in range(64)]
    polys = [list(p) for p in zip(*grid)]
    for p in polys:
        for lines in LINES:
            for i, j, k, l in lines:
                a, b, c, d = p[i], p[j], p[k], p[l]
                p[j] = (-5*a + 18*b - 9*c + 2*d) / 6
                p[k] = (2*a - 9*b + 18*c - 5*d) / 6
    den = lcm(*(x.denominator for p in polys for x in p))
    return [[x.numerator * (den // x.denominator) for x in p] for p in polys]


def halves(p, axis):
    """Midpoint de Casteljau subdivision with a common factor of eight."""
    left, right = [None] * 64, [None] * 64
    for i, j, k, l in LINES[axis]:
        a, b, c, d = p[i], p[j], p[k], p[l]
        left[i], left[j], left[k] = 8*a, 4*(a+b), 2*(a+2*b+c)
        left[l] = right[i] = a + 3*(b+c) + d
        right[j], right[k], right[l] = 2*(b+2*c+d), 4*(c+d), 8*d
    return left, right


def certify_box(polys, depth=0):
    """Exclude infeasible boxes or prove each target by coefficient bounds."""
    if any(max(p) < 0 for p in polys[:5]):
        return 1, depth
    pending = []
    for p in polys[8:]:
        if min(p) >= 0:
            continue
        if any(all(x >= y for x, y in zip(p, q)) for q in polys[5:8]):
            continue
        pending.append(p)
    if not pending:
        return 1, depth
    assert depth < 48, "Unresolved box"
    left, right = zip(*(halves(p, depth % 3) for p in (*polys[:8], *pending)))
    a, u = certify_box(left, depth + 1)
    b, v = certify_box(right, depth + 1)
    return a + b, max(u, v)


def verify_gradient():
    boxes, depth = certify_box(bernstein_coefficients())
    assert (boxes, depth) == (1779, 20)
    # Completing the square gives a loss of (K+1)N/2 in the price.
    loss = (K + 1) / 2
    H = F(1, 25)
    d = 1 - 2 * H
    assert loss == F(25, 4) and d == F(23, 25)
    assert 1 - d**2 < F(2, 5)**2
    assert d**2 * F(3, 20) > loss * H / 2 == F(1, 8)
    print(f"Bernstein: {boxes} terminal boxes, maximum depth {depth}, K = {K}, H <= {H}")


# 4. Numerical inequalities in the two-diagonal neighborhood argument.
def verify_neighborhood(a, h):
    e = F(1, 10**5)
    H_min = F(1, 25)
    s_min = H_min / 4
    assert a["g1"] == a["g2"] == F("0.035")
    assert h["g1"] == h["g2"] == F("0.008")
    # Bounds for max F_i on the two respective input classes.
    u = a["t10d"]
    v = max(a["t1ss"], a["t12d"])
    w = max(h[k] for k in T_LABELS if k in h)
    assert (u, v, w) == (F("0.019"), F("0.079"), F("0.115"))
    assert 1 / (1-e) <= F("1.001")
    assert (1-e) / 2 >= F("0.49")
    cost = 4 * F("1.001") * e * (1+e)

    # t >= 1 is impossible in both cases. For t < 1 rule out near_h.
    assert F("0.49") / 20000 > cost * max(w, u*(1+e) + v)
    assert 1 - e - F(1, 2) >= F("0.499")
    assert h["g1"] * F("0.499") * s_min > cost * w

    # For near_a, refine t <= 2s twice using the mass bound.
    assert cost < F("4.01") * e
    first = 41 * e
    assert a["g1"] * F("0.499") * first > F("4.01") * e * (u + 2*v)
    assert H_min > 2*first + (1+e)**2 / 26
    assert 26 * first < F("0.011")
    assert 1 - e - first/2 > F("0.999")
    last = F("2.3") * e
    assert a["g1"] * F("0.999") * last > F("4.01") * e * (u + F("0.011")*v)
    assert H_min > 2*last + (1+e)**2 / F("25.1")
    rho = F("0.00083")
    assert (last + e) * F("25.1") < rho

    # D_1,D_2 >= d, p <= 0.501s and d st <= S_2 <= 1.001 st.
    d = F("0.999")
    assert 1 - e - last >= d
    assert 1 - e - last/2 >= d
    assert (1+e)**2 / 2 + rho <= F("0.501")
    assert (1+e) * (1 + rho/4) <= F("1.001")

    # Cauchy bounds at the unrestricted site and the two diagonal sites.
    assert 4 * F("0.501") < F("1.416")**2
    assert 4 * F("1.001") < F("2.002")**2
    assert F("1.416") + F("2.002") < F("3.5") * d**2
    assert 4 * F("1.001") * (F("1.001") + 2*(1+e)) < (F("3.6") * d)**2

    # Compare the mixed terms with the removable 3 S_2 / 16.
    assert (1+e) * F("3.5") * F("3.6") / 2 < F("6.31")
    assert (1+e) * F("3.6")**2 / 4 < F("3.25")
    margin = F("0.185") - F("3.25") * rho
    assert margin > 0 and F("6.31")**2 * rho < margin**2
    assert F("0.185") < 3*d / 16
    print(f"Neighborhood: epsilon = {e}, rho < {rho}, mixed terms < 0.185 st")


def main():
    verify_price("unified_a")
    h = verify_price("unified_h")
    oblique = verify_price("oblique_h")
    # Remaining coefficients of 1-L after the high-scale correction.
    assert F(1, 2) - 6 * h["t0ss"] == F(23, 100)
    assert F(1, 2) - 6 * oblique["t0ss"] == F(91, 500)
    verify_gradient()
    verify_neighborhood(verify_price("near_a"), verify_price("near_h"))
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
