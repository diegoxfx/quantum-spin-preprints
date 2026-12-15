"""Regression checks for imbalance.tex, including rectangular failure effects."""
from math import sqrt
import numpy as np
from check_frontier import mat, f2, adj, det, inv, eq, bound, pol, rng

def test(rows, singular=False):
    a, b = [], []
    for n in rows:
        def block():
            z = rng.normal(size=(n,2))+1j*rng.normal(size=(n,2))
            if singular and rng.uniform()<.6:
                z[:,1] = (1.+2j)*z[:,0]
            return z
        a.append(block())
        b.append(block())
    x = [adj(u) @ v for u,v in zip(a,b)]
    m, n = a[0] @ a[1].T, a[2] @ a[3].T
    r, s = b[0] @ b[3].T, b[2] @ b[1].T
    e = [m,n,r,s]
    C = np.trace(adj(m) @ r @ adj(n) @ s)/4
    def rho(z):
        u,v = np.linalg.svd(z,compute_uv=False)[:2]**2
        return (u-v)/(u+v) if u>0 else 0.
    h = max(map(rho,e))
    w = lambda z:f2(z)/2
    for l,k in [(m @ adj(s) @ n,r),(m @ adj(s),r @ adj(n))]:
        eq(np.trace(adj(l) @ k), 4*C)
        bound(w(l)*w(k), (2*C.real)**2)
        bound(np.prod([w(z) for z in e])*(1.+3*h*h),w(l)*w(k))
    if singular:
        return
    g = [sqrt(det(z)) for z in x]
    tb = inv(a[1]) @ b[1]
    if rows[2]==2:
        qinv = inv(a[2]) @ b[2] @ tb.T
        u = adj(x[2] @ x[1].T)/(g[1]*g[2])
        eq(det(u),1)
        vals = np.linalg.eigvals(qinv @ u)
        assert min(vals.real)>0
        eq(vals.imag,0)
        eq(a[0] @ u @ a[3].T*g[1]*g[2], m @ adj(s) @ n)
    if rows[3]==2:
        q,p = inv(tb.T),(inv(a[3]) @ b[3]).T
        u,v = x[1].conj()/g[1],x[3].T/g[3]
        eq(u @ adj(q), (adj(a[1]) @ a[1]).conj()/g[1])
        eq(v @ adj(p), (adj(b[3]) @ b[3]).T/g[3])
        eq(a[0] @ u @ adj(b[2])*g[1], m @ adj(s))
        eq(b[0] @ v @ adj(a[2])*g[3], r @ adj(n))

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    for _ in range(300):
        test([4,2,2,3])
        test([3,2,4,2])
        test([4,3,3,4], True)
    print('OK: 900 prefixes, 1800 path factorizations and bounds.')
