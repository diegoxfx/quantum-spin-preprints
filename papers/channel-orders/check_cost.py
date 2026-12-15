"""Numerical regression for the cloner, the residual and the sharp relative threshold."""
import numpy as np
from scipy.special import roots_jacobi
from scipy.linalg import eigvalsh

if not __debug__:
    raise RuntimeError("Run without -O.")
rng = np.random.default_rng(784121)
I = np.eye(2)
basis = np.array([I, [[0, 1],[1, 0]], [[0,-1j],[1j,0]], np.diag([1,-1])])
bell = basis.reshape(4,4).T/np.sqrt(2.0)
S = np.eye(4) + np.outer(I.ravel(), I.ravel())
H = lambda x: x.conj().T

def lift(z):
    d = len(z)//2
    return np.kron(z, I).reshape(2,d,2,2,d,2).transpose(0,2,1,3,5,4).reshape(4*d,4*d)

def marg(z):
    d = len(z)//2
    return z.reshape(2,d,2,d).trace(axis1=0, axis2=2)

def pi(z):
    return z - np.kron(I/2, marg(z))

def split(z):
    d = len(z)//2
    W = np.kron(S, np.eye(d))
    e = W @ lift(z) @ W / 6
    b = 2*z/3 + np.kron(I, marg(z))/6
    assert np.linalg.norm(b-e.reshape(2,2,d,2,2,d).trace(axis1=1,axis2=4).reshape(2*d,2*d)) < 2e-10
    return b,e

def transform(z):
    d = len(z)//4
    W = np.kron(bell, np.eye(d))
    a = (H(W) @ z @ W).reshape(4,d,4,d)
    return sum(np.kron(basis[j], a[j,:,0,:]-a[0,:,j,:]) for j in [1,2,3])

def score(z,x,t):
    lam,V = np.linalg.eigh(z)
    return V @ ((H(V) @ x @ V)/(t*lam[:,None]+(1-t)*lam[None,:])) @ H(V)

def inner(a,b):
    return np.vdot(a,b).real

def herm(d):
    m = rng.standard_normal((d,d))+1j*rng.standard_normal((d,d))
    return (m+H(m))/2

x = np.diag([1.,0.,0.,1.])[:,::-1]
a = np.diag([3,1,1,3])/8
b,e = split(a)
u,v = split(x)
assert np.allclose((e @ lift(x) + lift(x) @ e), v)
assert np.isclose(inner(2*x,u),8/3) and np.isclose(inner(2*lift(x),v),8/3)
assert np.isclose(inner(score(a,x,.5),x),16/3)

for d in (1,2,3,5):
    for i in range(15):
        p = herm(2*d)
        p = p @ p + np.eye(2*d)/2
        p /= p.trace()
        x = herm(2*d)
        b,e = split(p)
        u,v = split(x)
        W = np.kron(I, marg(p))
        for t in [0.05, .28, .5, .89]:
            y = score(b,u,t)
            yt = lift(y)
            Z = v - (t*e @ yt+(1-t)*yt @ e)
            assert np.isclose(inner(score(e,v,t),v)-inner(y,u), inner(score(e,Z,t),Z),rtol=1e-9)
            g = pi(y)
            z = t*(W @ g/2 + pi(p @ g)/3) - (1-t)*(g @ W/2 + pi(g @ p)/3)
            assert np.linalg.norm(z-transform(Z)) < 1e-9
print("Cloner scores, residuals and compressed Pauli operators passed.")

z,w = roots_jacobi(110,1,1)
for n in range(2, 22, 2):
    zeros = roots_jacobi(n,1,1)[0]
    alpha = zeros[n//2]
    assert alpha**2 < np.pi**2/(4*(n+1)*(n+2))
    V = np.polynomial.chebyshev.chebvander(z,n-2)
    def res(t):
        Q = (V.T*w*(((z-t)**2-alpha**2*(1-t*z)**2))) @ V
        return eigvalsh(Q)[0]
    assert abs(res(0)) < 3e-12
    assert min(res(t) for t in np.linspace(-.99,.99,101)) >= -3e-12
print("Thresholds and the transformed Jacobi forms passed.")
