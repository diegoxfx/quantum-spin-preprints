"""Arb check of two finite erasure witnesses for the flagged cloner.

All spectra come from integer matrices with exact characteristic polynomials.
No optimized states or approximate eigenspaces enter the certificates.
"""
from flint import fmpz_mat, arb, ctx
from functools import lru_cache
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O.")
ctx.prec = 192
eye = lambda d: np.eye(d, dtype=np.int64)
X = np.diag([1,0,0,1])[:,::-1]
a = np.diag([3,1,1,3])

@lru_cache(maxsize=None)
def entropy(key,den):
    z = fmpz_mat([list(r) for r in key])
    assert z == z.transpose() and sum(z[j,j] for j in range(z.nrows())) == den
    # Strict positivity is verified for these examples.
    total = arb(0)
    count = 0
    for val,m in z.charpoly().complex_roots():
        assert val.imag.contains(0) and val.real > 0
        p = val.real/den
        total -= m*p*p.log()
        count += m
    assert count == z.nrows()
    return total

def h(v,den):
    return entropy(tuple(tuple(map(int,r)) for r in v),int(den))

def info(z,D):
    """Private entropy function of a single input before differencing."""
    assert np.max(abs(z)) <= 1000 and z.shape[0] in (4,16)
    d = len(z)//2
    g = z.reshape(2,d,2,d).trace(axis1=0,axis2=2)
    b = 4*z + np.kron(eye(2),g)
    S = np.kron(eye(4) + np.outer(eye(2).ravel(),eye(2).ravel()), eye(d))
    zz = np.kron(z,eye(2)).reshape(2,d,2,2,d,2).transpose(0,2,1,3,5,4).reshape(4*d,4*d)
    e = S @ zz @ S
    return (8*(h(b,6*D)-h(e,6*D))+h(z,D)-h(g,D))/9

def advantage(z,v,D):
    return info(z,D)-(info(z+v,D)+info(z-v,D))/2

# The two direct signals have identical unassisted inputs.
one = advantage(5*a,4*X,40)/2/arb(2).log()
assert arb("0.00003668") < one < arb("0.00003669")
print("One half-erasure, bits",one.str(20))
k = 3*arb(9).log()/16 - arb(5)/18
assert k > arb(1)/8 and k/(1+k)>arb(".11832")
print("Threshold for the unassisted one-use quantity", (k/(1+k)).str(18))

# Distinguished coordinates i=0, j=1. Nodes of weights 1,2.
tau = np.diag([1,1,1,2])
C,H = (np.zeros((4,4),dtype=np.int64) for _ in range(2))
C[0,2:] = 1
H[1,2:] = [-1,2]
z = 10*np.kron(a,tau)+8*np.kron(X,C+C.T)
v = np.kron(a,H+H.T)
# The full reference is sufficient. For all other subsets the proof gives zero.
three = advantage(z,v,400)/8
assert arb("1.425e-8") < three < arb("1.426e-8")
print("Three half-erasures, nats",three.str(20),"bits",(three/arb(2).log()).str(20))
print("PASS")
