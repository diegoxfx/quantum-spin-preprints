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
    q=Q(1,4)+f/12
    c=(1-q*q)/(1+q*q);s=2*q/(1+q*q);k2=(1+c)/2
    beta=Q(119,1500)*(1-f)+Q(3,20)*f-Q(2,125)*f*(1-f)
    w=c*beta;D=1+w*(1+1/c);alpha=2*w/c*D
    r=1-t;T=1+c*t;A=T+s*x;C=T-s*x;F=A*C;J=c+t
    zeta=c+(2*c+(c-1)/c)*w;p=Q(83,1000)+Q(19,100)*f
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
    Z=s*s*(1+s)**2/4
    E=pack(1,norm(B1),norm(B2),s**4*e**2,B1,B2,(s*s*e,0),mul(conj(B1),B2),sm(s*s*e,conj(B1)),sm(s*s*e,conj(B2)))
    VV=pack(0,e,e,e*(2*s*s*(J*J+s*s*y*y)+Z*e),a=(s*e*J,s*s*e*y),b=(-s*e*J,s*s*e*y))
    P=pack(w*(F+r*T*(1-s*s/2)/c)-D*e,w*F*(k2**2*e+r*s*s*A/(2*c)+norm(a)),w*F*(k2**2*e+r*s*s*C/(2*c)+norm(b)),0,sm(w,N),sm(w,O),w=sm(w*F,mul(conj(a),b)))
    hh=alpha*s/2*(r*T-2*k2*x*x)
    X=pack(r*T*s*s/2+hh*s,r*F*(1-s*s/2)*A,r*F*(1-s*s/2)*C,0,
           (r*s/4*(c*F-A*J)+hh*(c*A-J)/2,r*s/4*A*s*y+hh*s*y/2),
           (r*s/4*(C*J-c*F)+hh*(J-c*C)/2,r*s/4*C*s*y+hh*s*y/2),
           (hh*s**3*e/2,0),(r*F*c*J,r*F*c*s*y))
    v=[scale([a+b for a,b in zip(E,VV)],H),scale(P,2*e),scale(pack(1),e*e),scale(X,2*e*w/c),scale(E,s*s*H/(4*D)),scale(pack(0,1,1,l=(1,0)),-H*e),scale(pack(0,A,C,w=(c*J,c*s*y)),H*e),scale(pack(w=(c*s*y,-c*J)),H*e),scale(pack(1),-2*H*e)]

    def mix(a,b,d=1):
        return [x+d*y for x,y in zip(a,b)]
    A,P,T2,X,B,M,G,J0,Z=v
    M=scale(M,3*s*s)
    v=[A,mix(P,B,2*alpha),T2,B,M,G,J0,Z,
       scale(A,alpha),mix(mix(scale(P,alpha),X),B,-2*alpha),scale(T2,alpha),
       scale(M,alpha),scale(G,alpha),scale(J0,alpha),scale(Z,alpha)]
    return (1+q*q)**10*(1+q*q+2*beta)
def exponents():
 return [(8-i-j-k,i,j,k) for i in range(9) for j in range(9-i) for k in range(9-i-j)]
ix=exponents();index={a:i for i,a in enumerate(ix)}
def initial(sign):
    out=np.zeros((165,15,16),dtype=object);out.fill(Q(0))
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
