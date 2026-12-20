"""Rational construction of all 1-D factors; integer-only tensor kernel."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache
from pathlib import Path
import ctypes as ct
import sys
import numpy as np

def interp(d):
    nodes=[F(2*j+1,2*d+2) for j in range(d+1)]
    a=[[comb(d,j)*x**j*(1-x)**(d-j) for j in range(d+1)]+[F(i==j) for j in range(d+1)] for i,x in enumerate(nodes)]
    for i in range(d+1):
        a[i]=[v/a[i][i] for v in a[i]]
        for j in range(d+1):
            if j!=i:a[j]=[z-a[j][i]*v for z,v in zip(a[j],a[i])]
    return nodes,np.array(a,dtype=object)[:,d+1:]
def coeffs(func,N,d,jump=None):
    x,M=interp(d)
    rows=[]
    for i in range(N):
        y=np.array([func((z+i)/N) for z in x],dtype=object)
        B=M@y.reshape(d+1,-1)
        B=B.reshape(y.shape)
        if i==0:rows.append(B[0])
        else:assert np.array_equal(rows[-1],B[0]*(jump[1] if jump and i==jump[0] else 1))
        # The first row of each subsequent piece is identical to the previous
        # last row, up to overall positive rescaling at the first spline knot.
        rows.extend(B[1:])
    return np.array(rows,dtype=object)
def spl(n,d,x):
    t=[F(0)]*d+[F(k,n) for k in range(n+1)]+[F(1)]*d
    @lru_cache(None)
    def b(k,h,r):
        if not h:return F(r==0 and t[k]<=x<t[k+1])
        out=F(0)
        if t[k+h]>t[k]:
            out+=(h*b(k,h-1,r-1) if r else (x-t[k])*b(k,h-1,0))/(t[k+h]-t[k])
        if t[k+h+1]>t[k+1]:
            out-= (h*b(k+1,h-1,r-1) if r else (x-t[k+h+1])*b(k+1,h-1,0))/(t[k+h+1]-t[k+1])
        return out
    return np.array([[b(k,d,r) for k in range(n+d)] for r in range(3)],dtype=object)
def arrays(file):
    lines=Path(file).read_text('ascii').splitlines()
    n,d,e,l,u,v,w,den=map(int,lines[0].split())
    assert (n,d,e,l,u,v,w,den)==(12,3,8,2,7,6,8,10**12)
    modes=[(m,(e-m)//2,i,j) for m in range(l+1) for i in range(1+(e-m)//2) for j in range(1+(e-m)//2)]
    cols=len(modes)
    X=np.array([[F(int(z),den) for z in row.split()] for row in lines[1:]],dtype=object)
    assert X.shape==(n+d,cols) and d>=3
    for k,(m,h,i,j) in enumerate(modes):
        assert all(X[:,k]==X[::-1,modes.index((m,h,j,i))])
        assert X[0,k]==(0 if m else X[0,modes.index((m,h,0,j))])
    mid=spl(n,d,F(1,2))[0]@X
    root=4*sum(z for z,(m,h,i,j) in zip(mid,modes) if m+i+j==0)
    terminal=2*sum(z for z,(m,h,i,j) in zip(mid,modes) if i+j==2*h)
    boundary=sum(z for z,(m,h,i,j) in zip(X[0],modes) if m+i==0 and j==h)
    print('root',root,'terminal',terminal,'boundary',boundary,flush=True)
    assert terminal==F(750000375001,750000000000) and boundary==F(1,2000000)
    assert root/terminal==F(1034480380415,750000375001)
    def A(s):
        a,b,c=spl(n,d,s)
        r=s if s<F(1,n) else F(1)
        z=np.array([s*s*c,s*b-a,a],dtype=object)/r
        z[1:,0]=F(0) # B_0 multiplies a radial constant
        return z@X
    def radial(p):
        out=[]
        for m,h,i,j in modes:
            b=[F(0)]*6
            for a in range(h-i+1):
                z=m+2*(i+a)
                y=comb(h,i)*comb(h-i,a)*(-1)**a*p**z
                b[0]+=y
                b[1]+=y*z/p
                b[2]-=y*m/p
                b[3]+=y*z*(z-1)/(p*p)
                b[4]+=y*m*(1-z)/(p*p)
                b[5]+=y*(z-m*m)/(p*p)
            out.append(b+[comb(h,j)*p**(m+2*j)*(1-p*p)**(h-j)])
        return np.array(out,dtype=object).T
    def angle(t):
        out=[]
        for m,h,i,j in modes:
            a,b=F(1),F(0)
            for _ in range(2*m):a,b=a-t*b,b+t*a
            out.append([a*(1+t*t)**(l-m),b*(1+t*t)**(l-m)])
        return np.array(out,dtype=object).T
    D=coeffs(A,n*u,d,(u,n))
    R=coeffs(radial,v,e)
    T=coeffs(angle,w,2*l)
    assert all(T[:,0,0]>0)
    T=T/T[:,0:1,0:1]
    signs=np.array([[(-1)**(m+r) for m,h,i,j in modes] for r in range(2)],dtype=object)
    T=np.vstack((T,T*signs))
    return root,D,R[:,:6],R[:,6],T
def verify(file):
    root,*arr=arrays(file)
    assert root==F(206896076083,150000000000)
    ns,nu,_,nt=map(len,arr)
    k=arr[0].shape[-1]
    assert k<=64
    D,P,R,T=[np.max(np.abs(z),axis=0) for z in arr]
    for i,(a,b) in enumerate(zip((0,1,1,2,2,2),(0,0,1,0,1,0))):
        d,p,t=D[a],P[i],T[b]
        err=1+sum((p*R*t+d*R*t+d*p*t+d*p*R+d))*F(1,512)
        print('entry',i,'error x 3',int(3*err)+1)
        assert 3*err<1024
    ints=[]
    for a,bound in zip(arr,(128,128,1,2)):
        vmax=max(abs(z) for z in a.flat)
        print(a.shape,'max',vmax,flush=True)
        assert vmax<=bound
        ints.append(np.array([int(z*2**39) for z in a.flat],dtype=np.int64).reshape(a.shape))
    lib='verify.dll' if sys.platform=='win32' else 'verify.so'
    f=ct.CDLL(str(Path(__file__).resolve().with_name(lib))).verify
    f.argtypes=[ct.c_int]*4+[ct.c_void_p]*4
    f.restype=ct.c_longlong
    val=f(ns,nu,nt,k,*(z.ctypes.data for z in ints))
    print('checked',val,'of',ns*nu*nu*nt,flush=True)
    assert val==ns*nu*nu*nt
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O to enable all checks.')
    verify(sys.argv[1])
