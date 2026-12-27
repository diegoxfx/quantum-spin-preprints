"""Independent checks of the optimal-filter frequency bounds in Section 8.

Run python -B verify_frequency.py with Python >= 3.10 and NumPy.
The main arguments are analytic. Floating-point tests are only diagnostics.
"""
from itertools import permutations, product
from math import cos, sin, sqrt, pi, tanh, asinh, cosh, sinh, exp
from fractions import Fraction as R
from functools import reduce
import numpy as np
from verify_filter import I, J, Z, Y, physical, check

rng = np.random.default_rng(27421)
X = I[::-1]
YP = -1j * J
d = np.array([float(i.bit_count() == 2) for i in range(16)]) / sqrt(6)
pix = np.eye(16)
for k in range(5):
    v = np.array([float(i.bit_count() == k) for i in range(16)])
    pix -= np.outer(v,v)/(v@v)


def tensor(seq):
    return reduce(np.kron,seq)


def effect(v, eye=1.):
    a,b,c = v
    return eye*I + a*X + b*YP + c*Z


def shift(x):
    return np.array([[cos(x),sin(x)],[-sin(x),cos(x)]])


def parameters(c):
    S = 1+c
    z = S-1/(2*S)
    g = asinh(sqrt((z-1)/(1-c)))
    r = tanh(g)
    f = (2*S*S-1)/(4*(S*S-1))
    K = z*z/((1+2*c*c)*f*cosh(g)**4)
    H = 1+4*r*r+r**4
    q = (1-r)/(1+r)
    L = (1+4*q+3*q*q)/8
    gamma = 2*r*r
    U = 1/(H+gamma)
    check(U,2/((1+r)**4+(1-r)**4))
    check(U-L,r*(1-r)**2*(r*r+5)/(2*(1+r)**2*(r**4+6*r*r+1)))
    check(1-r*r,2*(1-c*c)/(2*c+1))
    check(K*U,c*(c-1)**2*(c+2)*(2*c*c+4*c+1) /
          ((2*c*c+1)*(c**4+8*c**3+10*c*c-1)))
    check(L,(1-r/2)/(1+r)**2)
    assert 0 < L <= 1/(H+gamma) < 1/H
    return g,r,f,K,H,L,gamma


def verify_orbit(c):
    psi = physical(np.diag([1,c,c,0])/sqrt(1+2*c*c)).ravel()
    g,r,f,K,H,L,gamma = parameters(c)
    for sign in (1.,-1.):
        for u in rng.uniform(-1.6,1.6,12):
            O = shift(rng.uniform(0,2*pi)) @ np.diag([1.,sign])
            G = (cosh(u/2)*I+sinh(u/2)*YP) @ O
            check(G.T@G,I)
            A = np.diag([exp(g/2),exp(-g/2)]) @ G
            A /= sqrt(cosh(g)*cosh(u))
            E = A.conj().T@A
            y = sign*tanh(u)
            check(E,I+y*YP+r*sqrt(1-y*y)*(O.T@Z@O))
            out = tensor([A]*4)@psi
            w = np.vdot(out,out).real
            check(w/(K*(1-y*y)**2),1,4.e-8)
            check(abs(np.vdot(Y,out))**2/w,f,4.e-8)
            # Change to the basis diagonalizing the physical Pauli Y.
            U = np.array([[1.,1.],[1j,-1j]])/sqrt(2)
            W = tensor([U.conj().T@E@U]*4)
            check(d@W@d,H*(1-y*y)**2)
            check(pix@W@d,0)
    return K,H,L,gamma


def completeness():
    # Evaluate the finite POVM as 16 by 16 matrices without using
    # its two moment equations. The columns are in the Dicke basis axes.
    for r in (.06,.35,.75,.99):
        H = 1+4*r*r+r**4
        weights = np.array([1.,r*r+r**4,3*r*r])/H
        total = np.zeros((16,16),complex)
        for k in range(8):
            n = np.array([cos(k*pi/4),sin(k*pi/4),0.])
            m = np.array([-n[1],n[0],0.])
            for j,row in enumerate(((r*n,)*4,(n,n,n,-n),(n,-n,m,-m))):
                for vs in permutations(row):
                    W = tensor([effect(v) for v in vs])
                    total += weights[j]*W/(24*8)
                    check(d@W@d,H if j==0 else 0.)
        check(total,np.eye(16))
        q = (1-r)/(1+r)
        h = 1/(1+r)
        check(0,h*r-(1-h))
        successes = 0.
        for pattern in product([-1,1],repeat=3):
            maj = 1 if sum(pattern)>0 else -1
            w = h/8
            for s in pattern:
                if s!=maj:
                    check(s*r,q*maj*r+(1-q)*s)
                    w *= q
            successes += w
        check(successes,(1-r/2)/(1+r)**2)
        assert max(1/8,h**4)<h**3<successes
        for b in np.linspace(0.,1.,101):
            lhs=(1-r+r*b*b)*(1+r*b)*(1+r-2*r*b*b)-(1-r*r)
            rhs=r*b*(1-b)*(1-r*r+(3*r-r*r)*b+2*r*(1+r)*b*b+2*r*r*b**3)
            check(lhs,rhs)
            assert rhs>=0
    print("Full separable POVMs and local protocol: passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    completeness()
    print("LOCC at optimal fidelity. 'exact' uses Sections 9 and 10.")
    for c in (.367,.4,.5,.51,.53,.7,.93,.99,.9999):
        K,H,L,gamma = verify_orbit(c)
        # Compare r^2 using rational c to include the exact boundary c=1/2.
        a = R(str(c))
        r2 = (2*a*a+2*a-1)/(2*a+1)
        exact = R(1,4) <= r2 <= R(121,400) or R(999,1001)**2 <= r2 < 1
        if exact:
            report = f"exact={K*L:.10g}"
        else:
            report = f"lower={K*L:.10g}  upper={K/(H+gamma):.10g}"
        print(f"c={c:6g}  {report}  SEP={K/H:.10g}")
    for alpha in (.08,.04,.02):
        g,r,f,K,H,L,gamma = parameters(cos(alpha/2))
        assert 999/1001 < r < 1
        check((K*L/alpha**4-7/1152)/alpha**2,25/27648,2e-6)
        if alpha == .02:
            check(K/H/alpha**4,7/864,1.e-6)
            check(H*L,.75,1.e-7)
        print(f"alpha={alpha:g}  optimal_LOCC/alpha^4={K*L/alpha**4:.10f}"
              f"  SEP/alpha^4={K/H/alpha**4:.10f}")
    print("Optimal effects, probabilities, actual output fidelity: passed")
