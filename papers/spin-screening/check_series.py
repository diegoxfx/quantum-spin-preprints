"""Small full-spin checks. Python 3.10+, python-flint 0.9.0.
Integer combinatorics and Arb balls. No free-fermion reduction is used.
"""
from math import factorial, comb
from fractions import Fraction as F
from flint import arb, arb_mat, ctx


def coefficient(r):
    s = [1]+[0]*r
    for n in range(1, r+1):
        s = [0]+[j*s[j]+s[j-1] for j in range(1, r+1)]
    v = [(-1)**j*factorial(j)*s[j] for j in range(r+1)]
    return sum(F(v[i]*v[j], (i+j)*factorial(r)**2)
               for i in range(1, r+1) for j in range(1, r+1))


def scale(r, delta):
    return F(3, 8*2**r) if delta else F(1, 2*4**r)


def spin(r, delta):
    n = 1 << (r+1)
    H = arb_mat(n, n)
    for a in range(n):
        for j in range(r):
            different = ((a >> j) ^ (a >> (j+1))) & 1
            H[a, a] += delta*(1-2*different)*.25
            if different:
                H[a, a ^ (3 << j)] += .5
    return H


def partial(M, left):
    n = M.nrows()//2
    if left:
        return arb_mat([[M[i, j]+M[i+n, j+n] for i in range(n)] for j in range(n)])
    return arb_mat([[M[2*i, 2*j]+M[2*i+1, 2*j+1] for i in range(n)] for j in range(n)])


def deficit(rho, order=15):
    # D(rho || I/d) = tr[(I+E) log(I+E)]/d, tr E = 0.
    n = rho.nrows()
    E = rho*n
    for j in range(n):
        E[j, j] -= 1
    x = max(sum(abs(E[i, j]) for j in range(n)).upper() for i in range(n))
    assert x < 1
    term = E
    acc = arb(0)
    for k in range(2, order+1):
        term = term*E
        acc += (-1)**k * term.trace()/(k*(k-1)*n)
    error = x**(order+1)/(order*(order+1)*(1-x))
    return acc+arb(0, error)


def check(r, delta):
    b = arb(1)/1000
    H = spin(r, delta)
    M = ((-b)*H).exp()
    rho = M / M.trace()
    bc = partial(rho, True)
    ab = partial(rho, False)
    cmi = deficit(rho) + deficit(partial(bc, False)) - deficit(ab) - deficit(bc)
    coef = coefficient(r) * scale(r, delta)
    ratio = cmi / (b**(2*r)*coef.numerator/coef.denominator)
    assert cmi > 0 and abs(ratio-1) < .02
    print(("XXX" if delta else "XX "), "r", r, "K", coefficient(r),
          "coefficient", coef, "ratio", ratio.str(9), flush=True)


if __name__ == "__main__":
    ctx.prec = 208
    assert coefficient(1) == F(1, 2) and coefficient(2) == F(1, 24)
    for r in range(1, 6):
        for d in (0, 1):
            check(r, d)
    ctx.prec = 144
    for r in (5, 10, 20, 40, 80):
        k = coefficient(r)
        ratio = arb(k.numerator)/k.denominator * (arb.pi()*r).sqrt() * arb.pi()**(2*r)/4
        print("r", r, "K/asymptotic", ratio.str(9))
