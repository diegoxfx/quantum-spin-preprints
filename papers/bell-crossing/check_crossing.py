"""Readout of the square. Finite checks, separate from the asymptotic proofs."""
from itertools import product
from functools import reduce
from fractions import Fraction
import numpy as np
from flint import arb, ctx

ctx.prec = 145
P = np.array([[[1, 0], [0, 1]], [[0, 1], [1, 0]],
              [[1, 0], [0, -1]], [[0, 1], [-1, 0]]], dtype=np.int64)
I, X, Z, J = P
bits = list(product(range(2), repeat=4))
tuples = list(product(range(4), repeat=4))

def tensor(*a):
    return reduce(np.kron, a)

def vec(a):
    return np.array([a(*i) for i in bits], dtype=np.int64)

# Vectors are twice their normalized versions.
w0 = vec(lambda a,b,c,d: a == b and c == d)
w1 = vec(lambda a,b,c,d: a == d and b == c)
Y = vec(lambda a,b,c,d: a == c and b == d)
switch = tensor(J,J,I,I)
wprime = switch @ w1
assert np.array_equal(w0-wprime, Y) and w0 @ wprime == 2
assert Y @ Y == w0 @ w0 == w1 @ w1 == 4 and Y @ (w0+wprime) == 0
assert (w0+wprime) @ (w0+wprime) == 12

# A local Bell-measurement tuple determines a unique input label.
orbit = np.array([tensor(p,q,I,I) @ Y for p in P for q in P])
assert np.array_equal(orbit @ orbit.T, 4*np.eye(16, dtype=np.int64))
rot = np.stack([tensor(*(P[j] for j in h)) for h in tuples])
hits = np.abs((rot @ orbit.T).transpose(0,2,1) @ Y)
assert (np.sum(hits == 4, axis=1) == 1).all()
assert (np.sum(hits == 4, axis=0) == 16).all()
assert np.isin(hits, [0,4]).all()
# For a nondiagonal test state compare the full weighted sum for the
# predicted labels with the numerator of its target fidelity.
probe = np.arange(-7,9,dtype=np.int64)
for i,k in enumerate(hits.argmax(axis=1)):
    assert (probe @ rot[i] @ orbit[k])**2 == (probe @ Y)**2

# The sum of the 27 characters is handled by orthogonality, avoiding
# floating point complex roots of unity. A phase exponent is reduced mod 3.
signatures = [tuple((x - v[3]) % 3 for x in v[:3]) for v in bits]
survive = {(j,k) for j in range(16) for k in range(16)
           if signatures[j] == signatures[k]}
assert survive == {(j,j) for j in range(16)} | {(0,15),(15,0)}
# On each of the 16 flag sectors compute all 256 Pauli choices. Rotations
# are signed permutations. The two maps on a sector are K and B as in
# the text. Store only surviving blocks. The integer row b is exactly
# 4 <0,+,0,+|, including the prefactor from B.
b = 2*tensor([1,0],[1,1],[1,0],[1,1])
def resource_blocks(flags):
    U = (-1)**flags[0] * tensor(*[J if flags[j] and j < 2 else I
                                  for j in range(4)])
    # indices 0,1 pertain to AB,CD and 2,3 to AD,BC
    edges = [(2,3,3,2)[j] if flags[j] else (0,0,1,1)[j] for j in range(4)]
    perm = np.array([a*64+b_*16+c*4+d for a,b_,c,d in
                      (tuple(h[e] for e in edges) for h in tuples)])
    V = rot[perm]
    return U@V, b@V

K, B = zip(*[resource_blocks(f) for f in bits])
N = len(tuples)
for j,k in survive:
    Kij = np.einsum('nri,nrj->ij',K[j],K[k], optimize=True)
    Bij = B[j].T @ B[k]
    if j == k:
        target = N*np.eye(16,dtype=np.int64)
        assert np.array_equal(Kij,target) and np.array_equal(Bij,target)
    else:
        target = N*np.outer(*((w0,w1) if j==0 else (w1,w0))) // 4
        assert np.array_equal(-2*Kij, target) and np.array_equal(Bij,target)
    assert np.array_equal(2*Kij+Bij, 3*N*np.eye(16,dtype=np.int64)*int(j==k))

# For each sign verify target overlap weight and response on the input.
for phase in (1,-1):
    v = K[0]@w0+phase*(K[15]@w1)
    assert np.array_equal(v, np.tile(w0-phase*wprime,(N,1)))
    # v scaled by twice sqrt(2), and SEP success seed weight is 2/3.
    p_sep = Fraction(2,3)*Fraction(int(v[0] @ v[0]),8)
    joint = Fraction(2,3)*Fraction(int(v[0] @ Y)**2,32)
    assert (p_sep,joint)==((Fraction(1,3),Fraction(1,3)) if phase==1
                           else (Fraction(1),Fraction(0)))
    p_local = Fraction(1,2)*Fraction(int(v[0] @ v[0]),8)
    assert p_local == (Fraction(1,4) if phase==1 else Fraction(3,4))
for z in (Fraction(i,20) for i in range(21)):
    optimum = (1+z)/(4-2*z)
    joint = lambda p: min(p*optimum,(p+z)/4)
    assert joint((2-z)/4)==(1+z)/8 and joint((2-z)/3)==(1+z)/6
    assert joint(Fraction(1))==(1+z)/4
    # Conditional confidence slack. The variables satisfy the two rank
    # bounds jointly. All arithmetic here is rational.
    for y0,w0_,e0,D0 in product([Fraction(0),Fraction(1,17)],repeat=4):
        plus = y0+e0
        minus = 4*(y0+w0_)+D0-plus
        if not (w0_ <= minus <= 1):
            continue
        beta = (1-z)/2
        resp = (1-beta)*plus+beta*minus
        score = (1-beta)*y0+beta*w0_
        slack = (1+z)*resp-(4-2*z)*score
        assert slack == (1+z)*z*e0+6*z*beta*w0_+(1+z)*beta*D0 >= 0
        if z and not slack:
            assert plus == y0 and resp == (2-z)*plus
print('Exact: 256 Bell tuples x 16 labels, 27 flag phases x 256 Paulis, both SEP effects.')

# Numerical claims with directed enclosures.
m = arb(128)
sq = arb(2).sqrt()
delta = 2+m+(3*m*m).sqrt()-2*sq*m
short = (arb(2).log()*delta/sq).exp()
whole = (arb(2).log()*delta/2).exp()
assert arb('0.00630724')<short<arb('0.00630725')
assert arb('0.02781324')<whole<arb('0.02781325')
assert arb('0.06814')<2-(1+arb(3).sqrt())/sq<arb('0.06815')
print('Intervals for m=k=128:',short,whole)
