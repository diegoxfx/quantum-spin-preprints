"""Exact rational interpolation to add the angle to the annulus proof."""
from mats import *
import mats
from flint import fmpq_mat, fmpz_mat
from time import monotonic
def row(f,d):return [comb(d,j)*f**j*(1-f)**(d-j) for j in range(d+1)]
def angle(sign,d=26):
    start=monotonic()
    J=[Q(j,d) for j in range(d+1)]+[Q(1,101),Q(2,103)]
    E=fmpq_mat([row(f,d) for f in J[:d+1]])
    I=E.inv()
    ys=[]
    ds=[]
    for f in J:
        den=setparam(f)
        z=initial(sign)
        ds.append(den)
        ys.append([den]+[den*y for y in z.flat])
    Y,d0=fmpq_mat(ys[:d+1]).numer_denom()
    M,d1=I.numer_denom()
    B=M*Y;div=d0*d1
    print('Interpolated',sign,monotonic()-start,flush=True)
    for f,vals in zip(J[-2:],ys[-2:]):
        V,d2=fmpq_mat([row(f,d)]).numer_denom()
        assert (V*B).entries()==[x*(d2*div) for x in vals]
    print('Crosschecked',sign,monotonic()-start,flush=True)
    D=[B[j,0] for j in range(d+1)]
    assert min(D)>0
    m=12
    # Equispaced nodes. Compute degree m rational-data interpolant for actual unscaled matrices.
    fs=[Q(j,m) for j in range(m+1)]
    Jm,d2=fmpq_mat([row(f,d) for f in fs]).numer_denom()
    T=Jm*B
    op=fmpq_mat([row(f,m) for f in fs]).inv()*fmpq_mat([[Q(int(i==j),T[j,0]) for j in range(m+1)] for i in range(m+1)])
    M,d3=op.numer_denom()
    A=M*T
    # residual numerator = B(f)-D(f)*A(f), in degree d+m Bernstein basis
    D=[B[j,0] for j in range(d+1)]
    G=fmpq_mat([[Q(comb(d,i)*comb(m,l-i),comb(d+m,l)) if 0<=l-i<=m else Q(0) for i in range(d+1)] for l in range(d+m+1)])
    H=fmpq_mat([[Q(comb(m,i)*comb(d,l-i),comb(d+m,l))*D[l-i] if 0<=l-i<=d else Q(0) for i in range(m+1)] for l in range(d+m+1)])
    g,d4=G.numer_denom(); h,d5=H.numer_denom()
    resid=(g*B)*(d3*d5)-(h*A)*d4
    low=min(D)*d3*d4*d5
    mx=max(abs(q) for q in resid.entries())
    print('Residual',m,float(Q(mx,low)),monotonic()-start,flush=True)
    data=np.array([int(x*2**48//d3) for y in A.tolist() for x in y[1:]],dtype='<i8').reshape((m+1,165,15,16))
    assert mx*10**12<low
    print('Norm',np.max(abs(data))/2**48,monotonic()-start,flush=True)
    assert np.max(abs(data))<24*2**48
    data=data.transpose(1,0,2,3)
    data.tofile(f'int{sign}.bin')
if __name__=="__main__":
    for sign in [1,-1]:angle(sign)
    maps().tofile('maps.bin')
