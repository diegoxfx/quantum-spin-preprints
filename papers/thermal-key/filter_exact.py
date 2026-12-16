"""Exact filter contractions adapted from the v1.2 compass-square calculation."""
from itertools import product
from fractions import Fraction as fmpq
if not __debug__:
    raise RuntimeError("run without -O")
A0=1579
B0=543
s=fmpq(1,32)
U=1+s+1/s
Z0=A0*U**2-3*B0
p0=(A0*U**2-9*B0)/(4*Z0)
t0=(A0*U**2-B0)/(4*Z0)
Delta=(9*B0-3*A0-2*A0*s)/(2*Z0)
zcoef=(A0*(s**2+1/s**2-1)-B0)/(8*Z0)
wcoef=(p0+Delta)/2

# Elements in the basis 1, √2, i, i√2. Exact rational arithmetic.
class FieldElement:
    def __init__(self,*x):
        self.v=tuple(fmpq(a) for a in x)+(fmpq(0),)*(4-len(x))
    def __add__(self,other):
        if not isinstance(other,FieldElement): other=FieldElement(other)
        return FieldElement(*(a+b for a,b in zip(self.v,other.v)))
    __radd__=__add__
    def __neg__(self):
        return FieldElement(*[-a for a in self.v])
    def __sub__(self,other):
        return self+(-other)
    def __mul__(self,other):
        if not isinstance(other,FieldElement): other=FieldElement(other)
        q=[fmpq(0)]*4
        for i,a in enumerate(self.v):
            for j,b in enumerate(other.v):
                q[i^j]+=a*b*(2 if i&j&1 else 1)*(-1 if i&j&2 else 1)
        return FieldElement(*q)
    __rmul__=__mul__
    def conj(self):
        a,b,c,d=self.v
        return FieldElement(a,b,-c,-d)
    def real(self):
        return FieldElement(*self.v[:2])
    def __eq__(self,other):
        if not isinstance(other,FieldElement): other=FieldElement(other)
        return self.v==other.v
def verify_exact():
    one=FieldElement(1)
    im=FieldElement(0,0,1)
    rr=FieldElement(0,1)
    half=fmpq(1,2)
    u=[one,im,(im-1)*rr*half,(-im-1)*rr*half]
    la=[v.conj()*v.conj() for v in u]
    assert la==[one,-one,im,-im]
    eta=rr*fmpq(1,8)
    ds=[eta,one,4*rr]
    assert ds[0]*ds[0]==s and ds[0]*ds[2]==one
    def power(k,i):
        return [one,la[i],la[i]*la[i]][k]
    X=[[ds[a]*power(a,i)*half for i in range(4)] for a in range(3)]
    Y=[[ds[2-a]*u[i].conj()*power(a,i).conj()*half for i in range(4)] for a in range(3)]
    for a,b in product(range(3),repeat=2):
        f=sum(X[a][i]*Y[b][i]*u[i] for i in range(4))
        g=sum(X[a][i]*Y[b][i]*u[i].conj() for i in range(4))
        assert f==int(a==b) and g==eta*int(b==a+1)
    # Build the untransposed physical 4-by-4 state with filters X† and Y^T.
    h=[[X[a][i].conj()*Y[b][j] for a,b in product(range(3),repeat=2)]
           for i,j in product(range(4),repeat=2)]
    def element(v,w):
        return sum(v[a*3+b]*(A0*w[a*3+b]-B0*w[b*3+a]).conj()
                   for a,b in product(range(3),repeat=2))
    M=[[element(v,w) for w in h] for v in h]
    def m(i,j,k,l):return M[i*4+j][k*4+l]
    assert sum(M[i][i] for i in range(16))==Z0
    assert sum(m(i,i,i,i) for i in range(4))==Z0*p0
    assert sum(m(i,i^1,i,i^1) for i in range(4))==Z0*t0
    KK=[[1,1],[-1,1]]
    z=sum(m(i,i,j,j).real()*KK[i][j-2] for i,j in product(range(2),range(2,4)))
    w=sum(m(i,j,j,i).real()*KK[i][j-2] for i,j in product(range(2),range(2,4)))
    assert z==rr*(Z0*zcoef) and w==rr*(Z0*wcoef)
    assert 3*A0-9*B0<0 and 9*A0-3*B0==12582
    assert p0+3*t0==1 and Delta>0 and 2*wcoef-p0==Delta
    print('Filter and four exact coordinates in Q(i,√2). Δ =',Delta,'≈',float(Delta))


if __name__ == "__main__":
    verify_exact()
