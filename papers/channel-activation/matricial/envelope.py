"""Exact even-resolvent moments and sufficient sizes. Python + python-flint."""
from verify_matrix import Mat, arb, build, chi, col, mat, q, K

if not __debug__:
    raise RuntimeError("Do not use -O.")

M = build(q(9876906, 10**6), q(27424134, 10**6), q(-11472455, 10**9))


def moments(A, R, v):
    C = A + R
    x = C.solve(v)
    u = (A - R) * x
    return ((v.transpose() * x)[0, 0],
            (u.transpose() * C.solve(u))[0, 0])


def verify(t, n, m):
    support = {5, 8, 3, 7, 2, 11}
    p = [(1 - t)/16 + t*int(i in support)/6 for i in K]
    assert sum(p) == 1 and min(p) > 0
    g = [sum(p[i]*chi(i, j) for i in K) for j in K]
    b, b1 = moments(mat(lambda i, j: g[i ^ j]*M[i-1, j-1]),
                    mat(lambda i, j: int(i == j)), col(lambda j: g[j]))
    e, e1 = q(0), q(0)
    for i in K:
        y, z = moments(M, mat(lambda j, k: int(j == k)*p[i]/p[i ^ j]),
                       col(lambda j: 1))
        e += p[i]*y
        e1 += p[i]*z
    gap = b - e
    assert n >= 2 and n % 2 == 0 and gap > 0 and e1 > b1 >= 0
    pi2_hi = q(986961, 100000)
    assert arb.pi()**2 < arb(pi2_hi)
    a = pi2_hi/(4*(n+1)*(n+2))
    margin = gap - (gap + e1 - b1)*a - b1*(a**2 + 2*a*(1-a)/(2*n+3))
    assert 0 < a < q(1, 2) and margin > 0
    assert 2**(m-1) < n + 16 <= 2**m
    print('t', t, 'helper', n+16, 'qubit uses', m, 'margin', float(margin))


if __name__ == '__main__':
    for args in [(q(94409904743266, 10**14), 886532, 20),
                 (q(9441, 10**4), 326, 9), (q(9442, 10**4), 32, 6),
                 (q(945, 1000), 10, 5), (q(95, 100), 4, 5), (q(96, 100), 2, 5)]:
        verify(*args)
    print('PASS')
