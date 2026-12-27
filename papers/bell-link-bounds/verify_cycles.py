"""Checks for Section 5 of Sharp bounds from link spectra in a coherent Bell square.

Run python -B verify_cycles.py with NumPy."""
from fractions import Fraction as F
from itertools import permutations
from math import sqrt
import numpy as np

I = np.eye(2)
Z = np.diag([1.,-1.])
J = I[::-1]*np.array([1.,-1.])[:,None]
rng = np.random.default_rng(271216)
b, t = F(8,5), F(459,100)
g = t-b
z2 = (b*b+1)**2/(b*b*g)
a, c = (2+t+b+z2)/4, (1+b)/2
d = a*c
w = 1/d
h = b/(2*d)
def wrat(x):
    return 2*((w-(x-1)/(4*a))**2 + (w-(b-1)/(4*c))**2 - w**2)


def exact():
    assert z2 == F(7921,4784) and b+z2 < t
    assert max(wrat(t),wrat(b+z2)) < F(-103,1000)
    assert h == F(294400,1177549) and F(1,4) < h < F(20001,80000)
    assert F(10000,10001)*h < F(20001,80008) < F(1,4)
    assert (1000-768-8)**2 > 2*128**2
    assert F(10000,10001)*(1000+F(1,10)) == 1000
    # Certify the strict radical comparison in the neighborhood estimate.
    delta = F(16,10**7)
    slack = F(20001,80000) - h - delta**2
    assert slack > 0 and slack**2 > 4*delta**2*h
    assert (F(3*7,5)-2)**2 > 2
    assert (1+2*F(1,8))/(1-2*F(1,8)) == F(5,3)
    print("W on the two representatives", wrat(t), wrat(b+z2))
    print("record ratio", h, "total bound", h*F(10000,10001))


def check(x,y,tol=2e-11):
    if not np.allclose(x,y,atol=tol,rtol=tol):
        raise AssertionError((x,y))


def adj(x):
    return x.conj().T


def fro2(x):
    return np.vdot(x,x).real


def G(K):
    E=adj(K)@K
    return E*(4/np.trace(E).real)


def test(gs):
    xa,xb,xc,xd=[m[:2,2:] for m in gs]
    ua = xa@xd.T@xc@xb.T
    uc = xc@xb.T@xa@xd.T
    us = (ua,ua.T,uc,uc.T)
    T = np.trace(ua@ua).real
    total = T
    for m,u in zip(gs,us):
        di = m[:2,:2]-np.trace(m[:2,:2])*I/2
        hi = (u+adj(u))/2
        ji = (u-adj(u))/(2j)
        check(fro2(hi)-fro2(ji),T)
        total += fro2(ji)-np.trace(hi@di).real+fro2(di)/4
    assert total < 1000
    return total


def normal(n):
    return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))


def example():
    L = np.diag([sqrt(b),1.])
    N = np.diag([1.,sqrt(b)])
    A = np.vstack((np.hstack((L,L@J)),[sqrt(g),0.,0.,-sqrt(z2)]))
    B = np.hstack((I,I))
    C = np.hstack((N,N@J))
    D = B.copy()
    # Full calculation on amplitudes, viewing AC as block indices.
    T = (np.einsum('ab,cd->acbd',A[:,:2]@B[:,:2].T,C[:,:2]@D[:,:2].T)
        +np.einsum('ad,cb->acbd',A[:,2:]@D[:,2:].T,C[:,2:]@B[:,2:].T))
    check(T[:2],sqrt(b)*np.einsum('ac,bd->acbd',I,I))
    check(T[2,0],np.diag([sqrt(g),-sqrt(z2)]))
    check(T[2,1],sqrt(b)*(sqrt(g)+sqrt(z2))*np.array([[0.,1.],[0.,0.]]))
    check(fro2(T)/8,float(d))
    check(fro2(T[:2])/8/float(d),float(h))
    assert np.linalg.matrix_rank(np.stack((I,T[2,0],T[2,1])).reshape(3,4)) == 3
    gs = list(map(G,(A,B,C,D)))
    check(test(gs),float(wrat(t)))
    print("amplitudes and projection: passed")
    return gs


def gauges(gs):
    u,v,l,n = [np.linalg.qr(normal(2))[0] for _ in range(4)]
    angles = rng.uniform(-np.pi,np.pi,3).tolist()
    angles.append(-sum(angles))
    ans = []
    for g,(s,t),phi in zip(gs,[(u,v),(u.conj(),n.conj()),(l,n),(l.conj(),v.conj())],angles):
        r=np.zeros((4,4),complex)
        r[:2,:2],r[2:,2:] = s,t*np.exp(1j*phi)
        ans.append(adj(r)@g@r)
    return ans


def symmetries(gs):
    swap = np.eye(4)[[2,3,0,1]]
    match = frozenset((frozenset((0,1)),frozenset((2,3))))
    diag = frozenset((frozenset((0,2)),frozenset((1,3))))
    def action(p, m):
        return frozenset(frozenset(p[i] for i in pair) for pair in m)
    count = 0
    for p in permutations(range(4)):
        if action(p,diag)!=diag:
            continue
        flip = action(p,match)!=match
        for _ in range(12):
            T = gauges(gs)
            v = [swap@T[j]@swap if flip else T[j] for j in p]
            check(test(v),float(wrat(b+z2 if flip else t)))
            check(test(gauges(v)),float(wrat(b+z2 if flip else t)))
            count+=1
    assert count==96
    print("permutations, phases and independent edge unitaries: passed")


def convex():
    check(test([np.eye(4)]*4),0.)
    worst = 0.
    for turn in range(4):
        for _ in range(180):
            gs = [G(normal(4)[:rng.integers(1,5)]) for k in range(4)]
            hs = gs.copy()
            hs[turn] = G(normal(4)[:rng.integers(1,5)])
            t = rng.uniform()
            ms = [(1-t)*x+t*y for x,y in zip(gs,hs)]
            err = test(ms)-(1-t)*test(gs)-t*test(hs)
            worst=max(worst,err)
    assert worst<2.e-10
    print("720 independent one-site splits: passed")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    exact()
    symmetries(example())
    convex()
