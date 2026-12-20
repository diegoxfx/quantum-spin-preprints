"""Exact symbolic checks for the three-cone functional. Requires SymPy."""
from itertools import permutations
from math import prod
from sympy import Poly

if not __debug__:
    raise RuntimeError("Run without -O or -OO")
from sympy import I, Rational, conjugate, expand, im, re, symbols

cyc = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
perms = list(permutations(range(3)))

def sq(x):
    return x*conjugate(x)

def price12(r, f, w, pure=False):
    A = [sq(x) for x in f]
    B = [sq(x) for x in w]
    C = [x*conjugate(y) for x, y in zip(f, w)]
    R = [re(x) for x in C]
    S = [im(x) for x in C]
    if pure:
        # The two unperturbed patterns have common local phases. Remove
        # them from the neutral terms and factor them out of the linear part.
        A = [1 if x == 1 else x*x for x in f]
        B = [1 if x == 1 else x*x for x in w]
        R = list(r)
        S = [0]*3
    neutral = (12-3*sum(x*x for x in r)
               + sum(r[i]**2*r[j]**2 for i,j,k in cyc)
               - 2*sum(A[i]*B[j] for i,j,k in perms)
               + sum(A[i]*A[j]*B[k]+B[i]*B[j]*A[k] for i,j,k in cyc)
               + 4*sum(r[i]*R[j]*S[k] for i,j,k in perms)
               - 6*sum(R[i]*R[j]*S[k] for i,j,k in cyc)
               - 2*S[0]*S[1]*S[2])
    phase = (-12*(f[0]*f[1]*f[2]+I*w[0]*w[1]*w[2])
             + 6*sum(r[i]*(w[i]*f[j]*f[k]+I*f[i]*w[j]*w[k]) for i,j,k in cyc)
             - 2*sum(r[i]*r[j]*(w[i]*w[j]*f[k]+I*f[i]*f[j]*w[k]) for i,j,k in cyc))
    if pure:return neutral, phase
    return neutral + re(phase)

def check_hessian():
    r = symbols("r:3", real=True)
    def complex_var(s):
        a,b = symbols(s+"x "+s+"y", real=True)
        return a+I*b
    f = [complex_var(f"f{j}") for j in range(3)]
    w = [complex_var(f"w{j}") for j in range(3)]
    rho = symbols("rho", real=True)
    eta, zeta = complex_var("eta"), complex_var("zeta")
    def line(t):
        return price12([r[0]+rho*t, *r[1:]],
                       [f[0]-I*eta*t, *f[1:]], [w[0]+zeta*t, *w[1:]])
    # Recover the quadratic coefficient by a centered second difference.
    lhs = line(0) - Rational(1,2)*(line(1)+line(-1))
    def block(j, k):
        d = 1-r[j]**2
        L = sq(f[j])+sq(w[j])
        R = re(f[j]*conjugate(w[j]))
        Ck = f[k]*conjugate(w[k])
        a = (w[j]-r[j]*f[j])*w[k]*eta
        b = (f[j]-r[j]*w[j])*f[k]*zeta
        T = sq(w[k])*sq(eta)+sq(f[k])*sq(zeta)
        return d*rho**2-2*rho*re(a+b)+(2-L)*T + 4*(r[j]-R)*re(
            conjugate(Ck)*conjugate(eta)*zeta)
    rhs = sq(rho-w[1]*w[2]*eta-f[1]*f[2]*zeta)+block(1,2)+block(2,1)
    assert expand(lhs-rhs)==0
    a = sq(w[0]-r[0]*f[0])+sq(f[0]-r[0]*w[0])
    b = ((1-r[0])**2*sq(f[0]+w[0])+(1+r[0])**2*sq(f[0]-w[0]))/2
    assert expand(a-b)==0
    print("Hessian decomposition and local identity verified.")

def check_reward():
    r = symbols("r:3", real=True)
    d = [1-u**2 for u in r]
    N12 = 2*sum(d[i]+d[j]*d[k] for i,j,k in cyc)
    for t in (0,1):
        a,b = (r, [1,1,1]) if t else ([1,1,1], r)
        neutral, phase = price12(r,a,b,pure=True)
        assert expand(neutral-N12)==0
        assert expand(phase+I**t*N12)==0
    assert price12([0]*3,[0]*3,[0]*3)==12
    print("Both patterns and root normalization verified.")

def check_angles():
    """Use c_i^2 + s_i^2 = 1. The local scalar phases have product -1."""
    r = symbols("r:3", real=True)
    c = symbols("c:3", real=True)
    s = symbols("s:3", real=True)
    d = [1-u*u for u in r]
    t = [u*u for u in s]
    N12 = 2*sum(d[i]+d[j]*d[k] for i,j,k in cyc)
    target = (N12 * (1+prod(c)+prod(s))
              + sum(d[i]*d[j]*(2*t[i]*t[j]-t[i]-t[j]) for i,j,k in cyc)
              + prod(d)*(sum(t[i]*t[j]-t[i] for i,j,k in cyc)+2*prod(c)*prod(s))
              - 2*sum(d[i]*r[j]*r[k]*(c[i]*s[i]+c[i]*s[j]*s[k]+s[i]*c[j]*c[k])
                      for i,j,k in cyc))
    f = [c[i]+I*r[i]*s[i] for i in range(3)]
    w = [r[i]*c[i]+I*s[i] for i in range(3)]
    f[0], w[0] = -f[0], -w[0]
    diff = Poly(price12(r,f,w)-target, *c, *s, *r)
    residual = {}
    for powers, coeff in diff.terms():
        odd = tuple(k % 2 for k in powers[:3])
        mon = prod((1-s[i]**2)**(powers[i]//2) for i in range(3))
        mon *= prod(x**k for x,k in zip((*s,*r),powers[3:]))
        residual[odd] = residual.get(odd, 0) + coeff*mon
    assert all(expand(p)==0 for p in residual.values())
    z = Rational(1,5)
    m = 2-Rational(9,4)*z*z-Rational(7,6)*z**3
    h = 2*z+z*z
    assert m > h > 0 and m*m-h*h > Rational(11,6)**2
    assert (1-z**2/2+z-z**3/6)**2 > 2*Rational(5,6)**2
    print("Angular identity and uniform rational estimates verified.")

if __name__ == "__main__":
    check_hessian()
    check_reward()
    check_angles()
