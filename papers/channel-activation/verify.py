"""Exact certificate for the noisy two-qubit Pauli channel. Python 3, no dependencies."""
from itertools import product

if not __debug__:
    raise RuntimeError("Run Python without -O so all assertions are enabled.")

indices = range(16)
special = {5, 8, 3, 7, 2, 11}  # XX,YI,IZ,XZ,IY,YZ in (I,X,Y,Z)^2

def mat(fn):
    return [[fn(i,j) for j in indices] for i in indices]

def combine(*terms):
    return mat(lambda i,j: sum(k*A[i][j] for k,A in terms))

def mul(A,B):
    return mat(lambda i,j: sum(A[i][k]*B[k][j] for k in indices))

def sign(i,j):
    return (-1)**sum(0 != a != b != 0 for a,b in zip(divmod(i,4),divmod(j,4)))

zero = mat(lambda i,j: 0)
Id = mat(lambda i,j: int(i==j))
Q = mat(lambda i,j: int(i==j and i in special))
D = combine((1,Id),(16,Q))
S = mat(sign)  # 4H
assert mul(S,S) == combine((16,Id))
assert all(sum(sign(i,a) for i in special if i^a in special) ==
           sum(sign(i,a) for i in special) for a in indices)
R = mul(mul(Q,S),Q)
assert combine((1,mul(R,R)),(-2,R),(-4,Q)) == zero
assert 8*102 - 5*112 > 0 and (8*102-5*112)**2 > 5*112**2

A = combine((4,Id),(1,S))  # 8U
B = mul(mul(A,Q),A)        # 64V
# W5 = 5W = (2560 A - 13568 B + 464 B^2)/4096
numerator = combine((2560,A),(-13568,B),(464,mul(B,B)))
assert all(numerator[i][j] % 4096 == 0 for i,j in product(indices,repeat=2))
W5 = mat(lambda i,j: numerator[i][j]//4096)
assert mul(S,W5) == combine((4,W5))
assert all(W5[i][i] == 5*D[i][i] for i in indices)
assert W5 == mat(lambda i,j: W5[j][i])
C20 = mat(lambda i,j: S[i][j]*W5[i][j])  # 20(H Hadamard W)
def check_psd(eps,linear,quadratic):
    T = combine((20,D),(eps,C20))
    P = Id
    for r in linear:
        P = mul(P,combine((1,T),(-r,Id)))
    for b,c in quadratic:
        assert b>0 and c>0 and b*b >= 4*c
        P = mul(P,combine((1,mul(T,T)),(-b,T),(c,Id)))
    assert P == zero
check_psd(-1,[0,3,88],[(316,4608)])
check_psd(+1,[37],[(632,2560),(404,5728)])
# The intertwining relation and preservation of all Pauli means.
for a in indices:
    for j in indices:
        assert sum(C20[j][i]*sign(i,a) for i in indices) == 4*W5[j][j^a]
    assert sum(W5[j][j^a] for j in indices) == 5*sum(D[i][i]*sign(i,a) for i in indices)
print("Exact identities verified for all 16 Pauli labels.")
