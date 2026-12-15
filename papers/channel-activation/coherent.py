"""Pauli channel plus independent qubit erasures. Exact integer spectra and Arb.
Run with Python 3.10+, NumPy, python-flint. No numerical optimizer is needed.
"""
import math
from itertools import product
from functools import lru_cache
import numpy as np
from flint import fmpz_mat, fmpz_poly, arb, ctx
if not __debug__:
    raise RuntimeError("Run without -O.")
ctx.prec = 160
I = np.eye(2, dtype=np.int64)
X = I[::-1]
Z = np.diag([1,-1]).astype(np.int64)
Y = Z @ X
P = np.stack([np.kron(a,b) for a,b in [(X,X),(Y,I),(I,Z),(X,Z),(I,Y),(Y,Z)]])
U = np.kron(I[1], I.ravel())
S = np.kron(I[1], X.ravel())
V = np.kron(I[0], (Y-Z).ravel())
W = np.kron(I[0], (Y+Z).ravel())


@lru_cache(maxsize=None)
def spectral_sum(coeff, den):
    """-sum lambda log2 lambda, including subnormalized blocks."""
    q = fmpz_poly(list(coeff))
    s = arb(0)
    tr = arb(0)
    count = 0
    for z,mult in q.complex_roots():
        count += mult
        if z == 0:
            continue
        assert z.imag.contains(0) and z.real > 0
        v = z.real / den
        s -= mult*v*v.log()/arb(2).log()
        tr += mult*z.real
    assert count == q.degree() and tr.contains(-coeff[-2])
    return s


def entropy(A, den):
    assert A == A.transpose()
    return spectral_sum(tuple(map(int,A.charpoly().coeffs())),int(den))


def grams(x, kept):
    """Input on K,L, then C and the extra qubits. Omit 1/sqrt(6)."""
    m = x.size.bit_length()-3
    assert x.size == 4*(1 << m) and x.dtype == np.int64
    # All vectors used below have |entry| <= 1000. The isometry consists
    # of signed permutations. At most 96 terms in any of these dot products.
    assert np.max(np.abs(x)) <= 1000 and m <= 4
    y = np.einsum('ebk,kt->bet',P,x.reshape(4,-1)).reshape(4,6,*([2]*m))
    axes = [2+i for i in range(m) if i in kept]
    erased = [2+i for i in range(m) if i not in kept]
    v = y.transpose(0,*axes,1,*erased).reshape(4 << len(axes),-1)
    return fmpz_mat((v@v.T).tolist()), fmpz_mat((v.T@v).tolist())


def full(a,b,num,den):
    na,nb = int(a@a),int(b@b)
    m = a.size.bit_length()-3
    scale = 6*den*na*nb
    total = arb(0)
    for flags in product((0,1), repeat=m):
        kept = {i for i,f in enumerate(flags) if f}
        for sign,G,H in zip((1,-1),grams(a, kept),grams(b, kept),strict=True):
            out = G*((den-num)*nb) + H*(num*na)
            assert sum(out[i,i] for i in range(out.nrows())) == scale
            total += sign*entropy(out,scale)
    return total / (1<<m)


def two_words():
    a = [-48,24,2,-1,48,-24,2,-1,500,0,6,0,500,0,-6,0]
    b = [0,0,7,-1,0,0,-7,1,0,0,0,0,0,0,0,0]
    return np.array(a,dtype=np.int64), np.array(b,dtype=np.int64)


def three_words():
    a = np.zeros(32,dtype=np.int64)
    b = a.copy()
    a[[2,7,14,16,21,28]] = [-578,34,-85,-802,26,119]
    b[[3,15,17,29]] = [-609,-39,-789,66]
    return a,b


def kernel_coefficient():
    """Exact coefficient of p log2(1/p) for the two-use input."""
    from flint import fmpq, fmpq_mat
    a,b = two_words()
    total = fmpq(0)
    for flags in product((0,1),repeat=2):
        kept = {i for i,f in enumerate(flags) if f}
        for sign,G,H in zip((1,-1),grams(a,kept),grams(b,kept),strict=True):
            rr,rank = fmpq_mat(G).rref()
            L = fmpq_mat(rr.tolist()[:rank]).transpose()
            proj = L*(L.transpose()*L).inv()*L.transpose()
            assert proj == proj.transpose() and proj*proj==proj and proj*G==G
            Z0 = fmpq_mat(H) - proj*H
            total += sign*sum(Z0[i,i] for i in range(Z0.nrows()))
    total /= 4*6*int(b@b)
    print('exact kernel coefficient',total,flush=True)
    assert fmpq(5034,100000)<total<fmpq(5035,100000)


def four():
    a = np.zeros((8,8),dtype=np.int64)
    b = np.zeros_like(a)
    a[:,[0,1,2,4]] = np.stack([1000*S,90*V+12*W,106*W,90*V-12*W],axis=1)
    b[:,[0,1,2,4]] = np.stack([1000*U,-18*V+7*W,29*W,-18*V-7*W],axis=1)
    return full(a.ravel(),b.ravel(),3,10**10)


def single(rows,n,num,den,direct=False):
    """One excitation with n copies of each row. Rare word is vacuum."""
    na = n*sum(int(v@v) for v in rows)
    nb = int(U@U)
    scale = 6*den*na*nb
    total = arb(0)
    for kept in [set(),{0}]:
        rg = [grams(v,kept) for v in rows]
        for party,sg in [(0,1),(1,-1)]:
            common = [g[party]*((den-num)*nb) for g in rg]
            rare = grams(U,kept)[party]*(num*na)
            for counts in product(range(n+1),repeat=len(rows)):
                if not any(counts):
                    continue
                v = common[0]*counts[0]
                for i in range(1,len(rows)):
                    v += common[i]*counts[i]
                ways = math.prod(math.comb(n,k) for k in counts)
                total += sg*ways*(entropy(v+rare,scale)-entropy(v,scale))
    result = total/(2 << (n*len(rows)))
    if direct:
        modes = n*len(rows)
        a = np.zeros((8,2**modes),dtype=np.int64)
        b = np.zeros_like(a)
        for j,row in enumerate(rows*n):
            a[:,1<<j] = row
        b[:,0] = U
        assert (result-full(a.ravel(),b.ravel(),num,den)).contains(0)
    return result


def run():
    kernel_coefficient()
    # Cross-check the grouped reduction against the full dilation on 4 uses.
    single([3*S+2*V,3*S-2*V,3*S+2*W],1,1,800,True)
    tests = [(2,lambda:full(*two_words(),1,10**18),'2.276e-20'),
             (3,lambda:full(*three_words(),1,40000),'3.328e-7'),
             (4, four, '2.185e-11'),
             (6, lambda:single([200*S+a*V+b*W for a,b in
                [(100,0),(31,95),(-81,59),(-81,-59),(31,-95)]],1,1,5000000),'9.57e-9'),
             (9, lambda:single([20*S+13*z for z in [V,-V,W,-W]],2,23,100000),'0.00003565'),
             (13,lambda:single([3*S+2*z for z in [V,-V,W,-W]],3,9,10000),'0.00018819'),
             (17,lambda:single([40*S+27*z for z in [V,-V,W,-W]],4,1,800),'0.00027885')]
    for k,fn,lo in tests:
        val=fn()
        print(k, 'coherent bits', val.str(20), 'qubits/use', (val/k).str(20),flush=True)
        assert val>arb(lo)
        if k==17:
            assert val/k>arb('0.00001640')
    print('PASS')


if __name__=='__main__':
    run()
