"""Independent rational reconstruction of the local polynomial and bootstrap."""
from flint import fmpq as R,fmpq_mpoly_ctx
class Cx:
    def __init__(self,r,i=0): self.r=r;self.i=i
    def __add__(self,b):
        b=cm(b);return Cx(self.r+b.r,self.i+b.i)
    __radd__=__add__
    def __neg__(self):return Cx(-self.r,-self.i)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        b=cm(b);return Cx(self.r*b.r-self.i*b.i,self.r*b.i+self.i*b.r)
    __rmul__=__mul__
    def __invert__(self):return Cx(self.r,-self.i)
    def sq(self):return self.r*self.r+self.i*self.i
def cm(v):return v if isinstance(v,Cx) else Cx(v)

from fractions import Fraction as Q
from collections import defaultdict
import ball_uniform as ba
import mats
def exact(f):
    ctx=fmpq_mpoly_ctx.get(('n','t','x','y','rd','di','rm','mi'))
    n,t,x,y,rd,di,rm,mi=ctx.gens()
    mats.setparam(f);c=mats.c;s=mats.s;k=mats.k2;l=1-k;w=mats.w;q=s/(1+c)
    D=1+w*(1+1/c)
    zeta=c+(2*c+(c-1)/c)*w
    d=Cx((1+3*f/10)*t+rd,di);m=Cx(rm+(-R(5,4)+f/5)*x,mi+(2+f/5)*y)
    u=(m+d)*R(1,2);v=(m-d)*R(1,2);z=u*v
    T=n+c*t;A=T+s*x;C=T-s*x;J=Cx(c*n+t,-s*y);F=A*C;r=n-t
    L=(1-zeta)*(n+t)**2/2+(1+zeta)*r*r/2+mats.p*(x*x+y*y)
    E=(1+u*Cx(-s*t+c*x,y)+v*Cx(s*t+c*x,y)+z*s*s).sq()
    W=(u+(~J)*z*s).sq()+(v-J*z*s).sq()+s*s*(1+s)**2*z.sq()/4
    P=F*((1+m*Cx(k*x,k*y)+d*(s*r/2)).sq()+k*k*(u.sq()+v.sq()))
    a=(-q+J*u+v*C, -1+J*u*q-v*(q*C))
    b=(q+u*A+(~J)*v, -1+u*(q*A)-(~J)*v*q)
    h=(1,q);hh=(1,-q)
    def K(i,j):
        return ((a[i]*(~a[j])+s*s*u.sq()*h[i]*h[j])*A+(b[i]*(~b[j])+s*s*v.sq()*hh[i]*hh[j])*C)*(r/(2*(1+q*q)))
    K0=K(0,0).r;K1=K(1,1).r;Kx=K(0,1)
    # Triangular factor equality and corrected projection (4).
    db=d*T+m*(s*x);mb=m*T+d*(s*x)
    xi=Cx(x,-y)
    X0=mb*k;X1=mb*k*xi-(l+db*(s/2))*r
    Y0=-k+db*(s/2);Y1=Y0*xi-mb*(l*r)
    rel=n*n-1-t*t-x*x-y*y
    assert (K0-(k*l*(1+x*x+y*y)+X0.sq()+X1.sq()))%rel==0
    assert (K1-(k*l*r*r+Y0.sq()+Y1.sq()))%rel==0
    dist=Kx-(xi*(k*l*r)+X0*(~Y0)+X1*(~Y1))
    assert dist.r%rel==0 and dist.i%rel==0
    proj=-(X1*l+Y0*k)+k*l*(1+r)
    predicted=-(db*(s/2)*(k-l*r)+mb*xi*(k*l))+k+l*r
    assert proj.r==predicted.r and proj.i==predicted.i

    Q0=(w/c)**2*((k*K0-l*K1)**2+s*s*Kx.sq())
    V=F*L*(E+W)-(D-w*P-w/c*(K0+K1))**2-R(26,5)/s**2*Q0
    V=V%(n*n-1-t*t-x*x-y*y)
    d=defaultdict(Q)
    for (p,*rest),v0 in V.to_dict().items():
        assert p<=1
        val=Q(int(v0.numerator),int(v0.denominator))
        d[tuple(rest)+(0,)]+=val
        if p:
            if sum(rest):d[tuple(rest)+(1,)]+=val
            else:
                d[(0,)*7+(2,)]-=val/2
                for j in range(3):
                    d[tuple(2*int(i==j) for i in range(8))]+=val/2
    d={k:v for k,v in d.items() if v}
    fr=Q(int(f.numerator),int(f.denominator))
    q=Q(1,4)+fr/12
    assert {k:v*q*q*(1+q*q)**10 for k,v in d.items()}==ba.scalar(fr)
if __name__=="__main__":
    for k in range(33):exact(R(k,32))
    print('All local polynomial coefficients at all 33 nodes matched the w1,w2 construction.')
