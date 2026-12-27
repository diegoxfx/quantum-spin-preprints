"""Reproducible checks accompanying the Bell-square memory calculations.

Run python -B verify_memory.py with Python 3.10+ and NumPy. The identities in
the paper are analytic. The finite tests below are regression checks only.
"""
from fractions import Fraction as F
from math import sqrt
import numpy as np
from numpy.linalg import norm, svd
from itertools import combinations, product

I = np.eye(2)
J = np.array([[0., 1.], [-1., 0.]])
Z = np.diag([1., -1.])
X = I[::-1]
sigma = np.array([Z, X, -1j * J])
Q = np.column_stack([I.ravel()] + [1j*s.ravel() for s in sigma]) / sqrt(2)
Y = np.einsum("ac,bd->abcd", I, I)/2
rng = np.random.default_rng(3281709)


def gaussian(*shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def close(x, y, tol=2e-10):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y, norm(x-y))


def coefficient_checks():
    # M2 at endpoints, exact rational interval bounds for M4.
    for x in [F(14, 5)*F(9, 100), F(279, 500)]:
        assert x-9*x*x/8 > F(18, 100)
    assert F(31, 5)*F(9, 100) == F(279, 500)
    assert F(14, 5)*F(7, 250) == 100*F(7, 250)**2
    assert F(9, 100)*9 == 100*F(9, 100)**2
    for vals in (
        ("0.028", "0.946", "0.28", "0.132", "0.67", "0.73", "0.985", 10),
        ("0.001", "0.998", "0.053", "0.232", "0.532", "0.0053", "0.999", 4)
    ):
        eps, lam, r, m, c, v, b, goal = map(F, vals)
        lo = (1-eps)*(1-F(14, 5)*eps)
        assert lo >= lam**2 and r*r >= F(14, 5)*eps and 1-eps >= b*b
        assert c >= F(1, 2) and (c-F(1, 2))**2 >= eps
        assert (lo-eps)/4 >= m and ((lo-eps)/2-2*m)**2 >= eps
        assert c*c*eps <= v*m*m
        rhs = ((lam-r/2)*b*goal-2)*m/(2*c*c)
        assert rhs > 0 and rhs**2 >= F(1, 2)+v/6+v*v/24
    print("Rational rounding and interval endpoints: passed")


def contract(links):
    m, n, r, s = links
    return np.einsum("ab,cd->abcd", m, n) + np.einsum("ad,cb->abcd", r, s)


def flat(t, indices):
    n = t.shape
    return t.transpose(indices).reshape(n[indices[0]]*n[indices[1]], -1)


def op(a):
    return svd(a, compute_uv=False)[0]


def projection_checks():
    for d in ((2, 2, 2, 2), (3, 2, 4, 5), (2, 4, 5, 3)):
        a, b, c, h = d
        for _ in range(30):
            m, n, r, s = gaussian(a,b), gaussian(c,h), gaussian(a,h), gaussian(c,b)
            m /= norm(m)
            r /= norm(r)
            vec = contract((m,n,r,s))
            t = gaussian(*d)
            alpha, beta = op(flat(t, (0,1,2,3))), op(flat(t, (0,3,2,1)))
            u = np.einsum("ab,dh->abdh", m, np.eye(h)).reshape(-1,h)
            v = np.einsum("ad,bj->abdj", r, np.eye(b)).reshape(-1,b)
            mass = svd(m.conj().T@r, compute_uv=False).sum()
            assert mass <= 1+1e-12
            B = (1+mass)*(alpha**2 + beta**2)
            w = np.column_stack([u,v])
            tt = t.transpose(0,1,3,2).reshape(a*b*h,c)
            proj = w @ np.linalg.pinv(w) @ tt
            assert norm(proj)**2 <= B*(1+1e-12)
            assert abs(np.vdot(t, vec))**2 <= B*norm(vec)**2*(1+1e-12)
    # Saturation by the two alternating tensors; flag weights need not be equal.
    for probs in ([1.0], [1/8]*8, [.12,.64,.24]):
        g = np.sqrt(probs)
        goal = np.zeros((2*len(g),)*4, dtype=complex)
        vec = np.zeros_like(goal)
        for j, h in enumerate(g):
            idx = (slice(2*j,2*j+2),)*4
            goal[idx] = h*Y
            if j == np.argmax(g):
                vec[idx] = contract((J,J/2,I,I/2))
        a = op(flat(goal, (0,1,2,3)))
        b = op(flat(goal, (0,3,2,1)))
        close(abs(np.vdot(goal,vec))**2, max(probs))
        close(2*(a*a+b*b), max(probs))
    print("Projection, unequal dimensions and saturation: passed")


def four_qubit_checks():
    close(Q.T @ np.kron(J,J) @ Q, np.eye(4))
    for n in range(250):
        v = gaussian(4,2,2)
        if n%4 == 0:
            v[n%3,0,:] = 0
        if n%4 == 1:
            v = np.array([J,J,I,I]) + 10**(-1.0-n%10)*v
        w = contract(v)
        y = np.vdot(Y, w)
        a, b = np.linalg.det(v).reshape(2,2).prod(axis=1)
        d = norm(w-y*Y)**2
        tol = 1e-10*norm(w)**2
        assert abs(2*(a+b)-y*y) <= d+tol
        assert abs(a-b) <= norm(w)*sqrt(d)+tol
    print("Magic-basis bounds including singular inputs: passed")


def cross_matrix(d):
    a,b,c = d
    return np.array([[0,-c,b],[c,0,-a],[-b,a,0]])


def local_op(z,v,second):
    m = z*I+1j*np.einsum("i,ijk->jk", v, sigma)
    return m.T if second else m


def physical_slice(blocks):
    (a,b,c,d) = blocks
    return contract((a[0]@b[0].T, c[0]@d[0].T, a[1]@d[1].T, c[1]@b[1].T))/2


def tangent_case(C, use_axial=False):
    # Synthetic matrix positions are A,C / B,D. Physical arrays are A,B,C,D.
    h = Q @ (np.block([[np.ones((1,1)), np.zeros((1,3))],
                       [np.zeros((3,1)),C]])/2) @ Q.T
    h = h.reshape((2,)*4).transpose(0,2,1,3)
    ell = Y-h
    # Factor each of the two rank-one matricizations independently.
    def factors(t, vertices):
        u,s,v = svd(flat(2*t, vertices))
        assert s[1] <= 1e-10*s[0]
        return (sqrt(s[0])*u[:,0]).reshape(2,2), (sqrt(s[0])*v[0]).reshape(2,2)
    m,n = factors(h, (0,1,2,3))
    rr,ss = factors(ell,(0,3,2,1))
    roots = np.array([[m,rr], [I,I], [n,ss], [I,I]])
    close(physical_slice(roots),Y)
    costs = []
    xs = []
    changes = []
    for j in range(4):
        first_group, second = (j%2 == 0), (j>=2)
        sign = 1 if second else -1
        c = C if first_group else C.T
        e,g = gaussian(2,3)
        tau = gaussian(1)[0]
        if use_axial:
            s0 = sign if first_group else -sign
            e = 1j*s0*np.array([0,0,sqrt(3/7)])
            g = -1j*s0*np.array([0,0,sqrt(2/7)])
            tau = sqrt(2/7)
        E,D = local_op(0,e,second),local_op(tau,c@g,second)
        changes.append(np.stack([(E+D)@roots[j,0],(E-D)@roots[j,1]]))
        x = np.r_[1j*e,1j*g,tau] if first_group else np.r_[-1j*g,-1j*e,tau]
        xs.append(x)
        qi = norm(e)**2+norm(g)**2+norm(c@(tau*I3+sign*cross_matrix(g)))**2
        costs.append(qi)


    def apply_sites(S):
        return physical_slice([changes[j] if j in S else roots[j] for j in range(4)])

    for i,cost in enumerate(costs):
        v = apply_sites({i})
        close(np.vdot(Y,v),0,3e-8)
        close(norm(v)**2, cost,3e-8)
    total = 0
    for i,j in combinations(range(4),2):
        value = np.vdot(Y,apply_sites({i,j}))
        close(value, xs[i]@xs[j], 5e-8)
        total += abs(value)**2
    assert 4*total <= sum(costs)**2*(1+1e-8)
    if use_axial:
        close(total,130/49, 5e-8)
    return total/sum(costs)**2


I3 = np.eye(3)


def tangent_checks():
    ratios = []
    for p in (1,1.3,3,10,25):
        a,b = (p+1/p)/2,(p-1/p)/2
        C = np.array([[a,-1j*b,0],[1j*b,a,0],[0,0,1]])
        close(C.T@C,I3)
        ratio = tangent_case(C,True)
        close(ratio, (130/49)/(4*(1+8/(7*p*p)))**2,3e-8)
        for _ in range(16):
            u,_ = np.linalg.qr(rng.normal(size=(3,3)))
            v,_ = np.linalg.qr(rng.normal(size=(3,3)))
            ratios.append(tangent_case((u*np.linalg.det(u))@C@(v*np.linalg.det(v))))
    print("Independent local maps, transposes, signs and boost: passed")
    print("Largest ratio among random tangent tests (not an upper bound):", max(ratios))


def example():
    # Physical sign readings, followed by two local memory isometries.
    success = 0
    for signs in product((-1,1), repeat=4):
        if np.prod(signs) == 1:
            data = np.array([[I,signs[j]*(J if j%2==0 else I)] for j in range(4)])/sqrt(2)
            out = physical_slice(data)/sqrt(2)
            p = norm(out)**2
            close(out,Y*sqrt(p))
            close(p,1/32)
            success += p
    close(success,1/4)

    for t in (1e-2,1e-3,1e-4,1e-5):
        maps = np.stack([sqrt(1-t)*I,sqrt(t)*Z])
        close(np.einsum("ijk,ijl->kl",maps.conj(),maps),I)
        v = np.einsum("xae,ycf,ebfd->abcdxy",maps,maps,Y)
        theta = np.einsum("abcd,abcdxy->xy",Y.conj(),v)
        eps = 1-norm(theta)**2
        s = svd(theta,compute_uv=False)[-1]**2/norm(theta)**2
        close(eps,2*t*(1-t))
        close(s,t*t/((1-t)**2+t*t))
        print(f"t={t:g}   error={eps:.10g}   s/eps^2={s/eps**2:.10f}")


def residual_examples():
    # Check the entangled reduced memory by applying the two isometries.
    witness = np.outer(J.ravel(),J.ravel()).reshape(2,2,2,2)/2
    witness = witness.transpose(0,3,2,1).reshape(4,4)
    close(op(witness),.5)
    for t in (1e-2,1e-3,1e-4):
        f = np.diag([1.,(1-t)/(1+t)])
        p = 2*t*t
        data = np.einsum("ij,jbcd->ibcd",f,Y)
        h = norm(data)**2/4
        close(h,(1+t*t)/(4*(1+t)**2))
        a,b = (1+t)/sqrt(2+2*t*t),(1-t)/sqrt(2+2*t*t)
        maps = np.array([np.diag([1.,sqrt(1-p)]),[[0,sqrt(p)],[0,0]]])
        close(np.einsum("ijk,ijl->kl",maps.conj(),maps),I)
        v = np.einsum("xae,ycf,ebfd->abcdxy",maps,maps,data/norm(data))
        eps = 1-norm(np.einsum("abcd,abcdxy->xy",Y,v))**2
        close(eps,1-((a+b*(1-p))**2+(b*p)**2)/2)
        rho = v.reshape(16,4).T @ v.reshape(16,4).conj()
        n,s = a*b*p,b*b*p*(1-p)
        close(np.trace(witness@rho)/(n-s), -1., 1e-8)
        r = a*a + b*b*(1-p)**2
        sep = np.diag([0.,0.,0.,b*b*p*p-s*s/r]).astype(complex)
        assert sep[3,3].real >= 0
        for z in (1,-1,1j,-1j):
            v0 = np.array([r**.25,z*sqrt(s)/r**.25])
            w = np.kron(v0,v0.conj())
            sep += np.outer(w,w.conj())/4
        close(np.trace(sep),1.)
        close(svd(rho-sep,compute_uv=False).sum()/(2*(n-s)),1.,1e-7)
        print(f"filter={t:g}  probability={h:.8f}  Dsep/eps^(3/2)={(n-s)/eps**1.5:.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    coefficient_checks()
    projection_checks()
    four_qubit_checks()
    tangent_checks()
    example()
    residual_examples()
    print("All checks passed.")
