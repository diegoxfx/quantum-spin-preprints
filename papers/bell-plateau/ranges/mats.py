"""Build the two degree-eight Bernstein arrays by exact rational arithmetic.
The 16 real entries in a row encode a 4x4 Hermitian matrix.
The generated files are temporary inputs for verify.cpp, never proof data.
"""
if not __debug__: raise RuntimeError("Run without -O")
import sys
assert sys.byteorder=='little'
from flint import fmpq as Q, fmpq_mpoly_ctx
from math import comb,factorial
import numpy as np
ctx=fmpq_mpoly_ctx.get(('t','x','y'))
t,x,y=ctx.gens()
def setparam(f):
    global v,c,s,k2,w,D,alpha,zeta,p
    q=Q(1,3)+3*f/20
    c=(1-q*q)/(1+q*q);s=2*q/(1+q*q);k2=(1+c)/2
    beta=Q(165,1000)+Q(245,1000)*f-Q(75,1000)*f*(1-f)
    w=c*beta;D=1+w*(1+1/c);alpha=2*w/c*D
    r=1-t;T=1+c*t;A=T+s*x;C=T-s*x;F=A*C;J=c+t
    zeta=c+(2*c+(c-1)/c)*w;p=Q(19,100)+Q(43,100)*f
    L=(1-zeta)*(1+t)**2/2+(1+zeta)*(1-t)**2/2+p*(x*x+y*y)
    H=F*L;e=1-t*t-x*x-y*y
    a=(k2*x+s*r/2,k2*y);b=(k2*x-s*r/2,k2*y)
    def norm(a):return a[0]**2+a[1]**2
    def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    def conj(a):return a[0],-a[1]
    def add(a,b):return a[0]+b[0],a[1]+b[1]
    def sm(a,v):return a*v[0],a*v[1]
    def pack(m=0,u=0,v=0,z=0,n=(0,0),o=(0,0),l=(0,0),w=(0,0),a=(0,0),b=(0,0)):
        return [m,u,v,z,*n,*o,*l,*w,*a,*b]
    def scale(M,a):return [ctx.constant(0)+a*v for v in M]
    N=(F*a[0]-r*s*(A*J+c*F)/(4*c),F*a[1]+r*s*A*s*y/(4*c))
    O=(F*b[0]+r*s*(C*J+c*F)/(4*c),F*b[1]+r*s*C*s*y/(4*c))
    B1=(-s*t+c*x,y);B2=(s*t+c*x,y)
    Z=s**4
    E=pack(1,norm(B1),norm(B2),s**4*e**2,B1,B2,(s*s*e,0),mul(conj(B1),B2),sm(s*s*e,conj(B1)),sm(s*s*e,conj(B2)))
    VV=pack(0,e,e,e*(2*s*s*(J*J+s*s*y*y)+Z*e),a=(s*e*J,s*s*e*y),b=(-s*e*J,s*s*e*y))
    P=pack(w*(F+r*T*(1-s*s/2)/c)-D*e,w*F*(k2**2*e+r*s*s*A/(2*c)+norm(a)),w*F*(k2**2*e+r*s*s*C/(2*c)+norm(b)),0,sm(w,N),sm(w,O),w=sm(w*F,mul(conj(a),b)))
    hh=0
    X=pack(r*T*s*s/2+hh*s,r*F*(1-s*s/2)*A,r*F*(1-s*s/2)*C,0,
           (r*s/4*(c*F-A*J)+hh*(c*A-J)/2,r*s/4*A*s*y+hh*s*y/2),
           (r*s/4*(C*J-c*F)+hh*(J-c*C)/2,r*s/4*C*s*y+hh*s*y/2),
           (hh*s**3*e/2,0),(r*F*c*J,r*F*c*s*y))
    d=1+2*beta
    R=[a+b for a,b in zip(E,VV)]
    v=[scale(R,H*s*s*d*d/4),scale(R,H*d*(1-s*s/2)),scale(R,H*s*s/4),
       scale(P,2*e*d),scale(X,2*e*beta),scale(pack(1),e*e*d),scale(pack(1),e*e*beta*beta*s*s*(2*r-L))]
    return (1+q*q)**10
def exponents():
 return [(8-i-j-k,i,j,k) for i in range(9) for j in range(9-i) for k in range(9-i-j)]
ix=exponents();index={a:i for i,a in enumerate(ix)}
def initial(sign):
    out=np.zeros((165,7,16),dtype=object);out.fill(Q(0))
    for ia,V in enumerate(v):
        for ib,z in enumerate(V):
            for (i,j,k),coef in z.to_dict().items():
                d=i+j+k;assert d<=8
                factor=Q(sign**i)*Q(8,5)**d*coef*Q(factorial(i)*factorial(j)*factorial(k)*factorial(8-d),factorial(8))
                for ind,(_,a,b,c1) in enumerate(ix):
                    val=comb(a,i)*comb(b,j)*comb(c1,k)
                    if val:out[ind,ia,ib]+=val*factor
    return out
def maps():
    out=[]
    for a in range(4):
        for b in range(4):
            if a==b:continue
            for i,coord in enumerate(ix):
                row=[coord[a]]
                for j in range(coord[a]+1):
                    c=list(coord);c[a]-=j;c[b]+=j
                    row.extend([index[tuple(c)],comb(coord[a],j)])
                out.append(row+[0]*(19-len(row)))
    return np.array(out,dtype="<i4")
