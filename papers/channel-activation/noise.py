"""Four paired uses, with arbitrary rational visibility and survival.
Checks the logical reduction on matrix units, then uses exact characteristic
polynomials and Arb. Requires coherent.py and its dependencies.
"""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
import numpy as np
from flint import fmpz_mat, arb
import coherent as ch

if not __debug__:
    raise RuntimeError("Run without -O.")

I,X,Y,Z=ch.I,ch.X,ch.Y,ch.Z

def rays():
    def U(a,b,c,d):
        return [a,0,b,c,-b,c,d,0]
    def V(e,f,g,h):
        return [0,e,f,g,f,-g,0,h]
    return np.array([U(-782,63,169,-330)+V(38,-259,122,-222),
                     V(781,25,-397,-197)+U(12,17,129,15)],dtype=np.int64)

def code():
    z=np.zeros((8,2),dtype=np.int64)
    z[[0,5],0]=[1,-1]
    z[[2,7],1]=[1,1]
    return z

def check_code():
    # Input order K,L,C. Decode (K,L,C) into (K xor C, other syndrome, L).
    # Columns indexed by Pauli bit c and phase h on K; inverse transformation.
    W=code()
    assert np.array_equal(W.T@W,2*I)
    errors=[np.kron(P,I) for P in ch.P]
    basis=np.hstack([np.kron(np.linalg.matrix_power(X,i)@np.linalg.matrix_power(Z,j),np.eye(4,dtype=np.int64))@W
                     for i,j in product((0,1),repeat=2)])
    assert np.array_equal(basis.T@basis,2*np.eye(8))
    # Expected isometries have entries divisible by 2 in unnormalized coordinates.
    banks=[[] for _ in range(4)]
    for P in errors:
        raw=basis.T@P@W
        assert not np.any(raw%2)
        mats=(raw//2).reshape(4,2,2)
        ix=[i for i,M in enumerate(mats) if np.any(M)]
        assert len(ix)==1
        banks[ix[0]].append(mats[ix[0]])
    assert sorted(map(len,banks))==[1,1,1,3]
    def pauli(M):
        return next(i for i,B in enumerate((I,X,Y,Z)) if np.array_equal(M,B) or np.array_equal(M,-B))
    assert sorted(map(pauli,max(banks,key=len)))==[0,1,3]
    # When C is erased, correct L by Z^K, then the K bit is redundant.
    corr=np.diag([1,1,1,-1]).astype(np.int64)
    for i,j in product((0,1),repeat=2):
        B=np.outer(I[i],I[j])
        G=W@B@W.T
        assert np.array_equal(G.reshape(4,2,4,2).trace(axis1=0,axis2=2),np.trace(B)*I)
        out=sum(P@G@P.T for P in errors).reshape(4,2,4,2).trace(axis1=1,axis2=3)
        # The I,Y,Z channel becomes I,X,Z upon conjugating the output by Z.
        R=np.kron(I,Z)@corr
        assert np.array_equal(R@out@R.T,2*np.kron(I,B+X@B@X.T+Z@B@Z.T))

def ent(M,scale):
    # M is similar to a positive semidefinite matrix. The exact characteristic
    # polynomial and the multiplicity of every root are invariant.
    coeff=tuple(map(int,M.charpoly().coeffs()))
    assert -coeff[-2]==scale
    return ch.spectral_sum(coeff,scale)

@lru_cache(maxsize=None)
def contribution(flags,good,v):
    r=rays()
    a,b=[int(x@x) for x in r]
    t=r.reshape(2,2,2,2,2)
    keep=[j+2 for j,y in enumerate(flags) if y]
    drop=[j+2 for j,y in enumerate(flags) if not y]
    k=1<<len(keep)
    C=t.transpose(0,1,*keep,*drop).reshape(4*k,-1)
    G=C@C.T
    n,d=v.numerator,v.denominator
    if good:
        weights=[d+3*n,d-n,d-n,d-n]
    else:
        weights=[3*d+n,3*d+n,3*d-3*n,3*d+n]
    assert sum(weights)*8*782**2<2**63
    M=np.zeros_like(G)
    for weight,P in zip(weights,(I,X,Y,Z)):
        D=np.kron(I,np.kron(P,np.eye(k,dtype=np.int64)))
        M+=weight*(D@G@D.T)
    # Each entry is bounded above in modulus by sum(weights)*8*782^2.
    # Apply the two positive rational row weights, a diagonal similarity of
    # the reference-receiver state with its square roots on both sides.
    J=fmpz_mat([[int(z)*(112*b if i<2*k else a) for z in row] for i,row in enumerate(M)])
    O=fmpz_mat([[J[i,j]+J[2*k+i,2*k+j] for j in range(2*k)] for i in range(2*k)])
    scale=sum(weights)*113*a*b
    return ent(O,scale)-ent(J,scale)

def real(x):
    return arb(x.numerator)/x.denominator

def evaluate(t,g):
    t,g=Q(t),Q(g)
    total=arb(0)
    for flags in product((0,1),repeat=3):
        j=sum(flags)
        w=g**j*(1-g)**(3-j)
        total+=real(w*g*(3-t)/4)*contribution(flags,True,2*t/(3-t))
        total+=real(w*g*(1+t)/4)*contribution(flags,False,2*t/(1+t))
        total+=real(w*(1-g))*contribution(flags,False,t)
    print('visibility',t,'survival',g,'block',total.str(21),'per use',(total/4).str(21),flush=True)
    return total

if __name__=='__main__':
    check_code()
    a,b=rays()@np.kron(code().T,np.eye(8,dtype=np.int64))
    exact=ch.full(a,b,1,113)
    value=evaluate('1','0.5')
    assert (exact-value).contains(0) and exact>arb('0.00052680001')
    assert value/4>arb('0.00013170')
    assert evaluate('.999','.499')>arb('0.0001193208')
    assert evaluate('.99710','.5')>arb('1.12e-6')>0>evaluate('.99709','.5')
    assert evaluate('1','.49704')>arb('5.67e-7')>0>evaluate('1','.49703')
    print('PASS')
