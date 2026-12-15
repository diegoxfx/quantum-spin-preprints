"""Finite complex-matrix checks for the conditional tests in section 8.

These calculations check algebra and conventions, not the limiting proof.
"""
import numpy as np

rng = np.random.default_rng(20261214)
I = np.eye(2, dtype=complex)
J = np.array([[0, 1], [-1, 0]], dtype=complex)
adj = lambda a: a.conj().T
inv = np.linalg.inv
det = lambda a: abs(np.linalg.det(a))
f2 = lambda a: np.vdot(a, a).real

def mat():
    r = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
    u, _, v = np.linalg.svd(r)
    return (u * np.exp(rng.uniform(-0.65, 0.65, 2))) @ v

def pol(z):
    u, _, v = np.linalg.svd(z)
    return u @ v

def root(h):
    s, v = np.linalg.eigh(h)
    return (v*np.sqrt(s)) @ adj(v)

def eq(a, b):
    assert np.allclose(a, b, rtol=2e-8, atol=2e-8), (a, b)

def bound(a, b):
    assert a + 2e-8*max(1, abs(b)) >= b, (a, b)

def wm(h, z, g, opp):
    x, y = root(h), root(g)
    return (det(h)*det(g))**0.25 * inv(x) @ pol(x @ z @ (inv(y) if opp else y)) @ inv(y)

def effect():
    a, b = mat(), mat()
    h, g = adj(a) @ a, adj(b) @ b
    u = pol(mat()) @ np.diag(rng.uniform(0, 1, 2)) @ pol(mat())
    x = root(h) @ u @ root(g)
    return np.block([[h,x],[adj(x),g]]), np.linalg.norm(u, 2)

def trtest(e, f, u, v, opp, scale=1.):
    z = np.zeros_like(I)
    l = np.block([[z,scale*u],[-v/scale,z]]) if opp else np.block([[scale*u,z],[z,-v/scale]])
    return np.trace(e @ l @ (f if opp else f.T) @ adj(l)).real

def check():
    # Exact product leaf in unnormalized units. Label order A,B,C,D.
    m = mat()
    a0, a2, b0, b2 = [mat() for _ in range(4)]
    a = [a0, (inv(a0) @ m).T, a2, (inv(a2) @ inv(m).T).T]
    b = [b0, (inv(b2) @ inv(m).T @ J).T, b2, (inv(b0) @ m @ J).T]
    t = [inv(x) @ y for x,y in zip(a,b)]
    d = [np.sqrt(det(x)*det(y)) for x,y in zip(a,b)]
    eq(np.prod(d), 1)
    eq(t[0] @ t[3].T @ t[2] @ t[1].T, -I)
    eq(np.einsum('ab,cd->abcd',m,inv(m).T)+
       np.einsum('ad,cb->abcd',m @ J, inv(m).T @ J),
       np.einsum('ac,bd->abcd', I,I))
    E = [adj(z) @ z for z in (np.hstack([x,y]) for x,y in zip(a,b))]
    e, x = effect()
    f, y = effect()
    for opp in [False, True]:
        j = 2 if opp else 3
        q = inv(t[1].T) if opp else inv(t[2] @ t[1].T)
        p = t[3].T if opp else I
        u, v = pol(q), pol(p)
        eq(trtest(e, np.eye(4), u,v,opp), np.trace(e).real)
        eq(trtest(np.eye(4), f, u,v,opp), np.trace(f).real)
        bound(trtest(E[0], E[j], u,v,opp), 8*d[0]*d[j])
        h, g = e[:2,:2], (f[2:,2:] if opp else f[:2,:2].T)
        u = wm(h,q,g,opp)
        v = wm(e[2:,2:],p,f[:2,:2],True) if opp else I
        eq(det(u),1)
        eq(det(v),1)
        ca = trtest(e,f,u,0*I,opp)
        cb = trtest(e,f,0*I,v,opp)
        eq(ca, 2*np.sqrt(det(h)*det(g)))
        eq(cb, 2*np.sqrt(det(e[2:,2:])*det(f[:2,:2])) if opp else
           np.trace(e[2:,2:] @ f[2:,2:].T).real)
        s = (cb/ca)**0.25
        bound(trtest(E[0], E[j], u,v,opp,s), 8*d[0]*d[j])
        bound(2*np.sqrt(ca*cb)*(1+x*y), trtest(e,f,u,v,opp,s))
        for k in {1,2,3}-{j}:
            h0 = adj(a[k]) @ a[k]
            z = mat()
            h1 = adj(z) @ z
            hh = h0+h1
            cost = np.sqrt(det(hh)*det(t[k]))*np.trace(inv(hh) @ h0).real/2
            bound(cost,d[k])

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    for _ in range(500):
        check()
    print('OK: 500 exact-leaf identities, 1000 pairs of complex conditional tests.')
