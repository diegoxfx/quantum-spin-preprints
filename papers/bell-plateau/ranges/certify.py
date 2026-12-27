"""Exact FLINT interpolation. Run in the directory containing controls.exe."""
from forms import check,minors,Q
from flint import fmpz_mat,fmpq_mat,fmpz
from pathlib import Path
import subprocess,sys
from math import prod
if not __debug__:raise RuntimeError("do not use -O")

def denominator(b):
    q=1+b
    U=q**4+4*b*b
    D=(b**3+3*b*b+5*b+1)*(b**3+5*b*b+3*b+1)
    W=(q*D)**2-(2*(1-b)*b*(q**4+2*b*b))**2
    return 2048*q**30*D**6*U**5*W*(q**4-4*b*b)

def generate(damp):
    nodes=list(range(2,212))
    rows=[]
    for b in nodes:
        _,_,det,factor=minors(Q(b),damp)
        p,rem=divmod(det,factor)
        assert not rem and factor*p==det
        row=(p*denominator(fmpz(b))).to_dict()
        if not rows:keys=sorted(row)
        assert set(row)<=set(keys)
        vals=[row.get(e,Q(0)) for e in keys]
        assert all(x.q==1 for x in vals)
        rows.append([x.p for x in vals])
        if b%40==0:print('damp',damp,'node',b,flush=True)
    A=fmpz_mat([[fmpz(i)**k for k in range(105)] for i in nodes])
    V,U=fmpq_mat([[fmpz(i)**k for k in range(105)] for i in nodes[:105]]).inv().numer_denom()
    B=(V*fmpz_mat(rows[:105]))/U
    assert A*B==fmpz_mat(rows)
    shape=23,10+4*damp,4,9,5,105
    buf=bytearray(prod(shape)*16)
    for key,row in zip(keys,B.transpose().tolist(),strict=True):
        i=0
        for v,n in zip(key,shape[:-1],strict=True):
            assert 0<=v<n
            i=i*n+v
        assert len(row)==105
        buf[i*1680:(i+1)*1680]=b''.join(int(v).to_bytes(16,'little',signed=True) for v in row)
    Path(f'd{damp}.bin').write_bytes(buf)
    print('degree 104 verified at all 210 nodes',damp,flush=True)

if __name__=='__main__':
    check()
    exe=Path('controls.exe' if sys.platform=='win32' else 'controls').resolve(strict=True)
    for d in [1,0]:
        generate(d)
        for mode in range(1-d,3):subprocess.run([str(exe),str(mode),str(d)],check=True)
    print('verified both polynomials and all five charts')
