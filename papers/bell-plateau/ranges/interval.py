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
    data=np.array([int(x*2**46//row[0]) for row in B.tolist() for x in row[1:]],dtype='<i8').reshape((d+1,165,7,16))
    print('Norm',np.max(abs(data))/2**46,monotonic()-start,flush=True)
    assert np.max(abs(data))<64*2**46
    data.tofile(f'int{sign}.bin')
if __name__=="__main__":
    for sign in [1,-1]:angle(sign,32)
    maps().tofile('maps.bin')
