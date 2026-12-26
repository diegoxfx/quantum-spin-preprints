"""Independently compare symbolic expressions with the input matrices, using exact rationals."""
from flint import fmpq as Q,fmpq_mpoly_ctx
from itertools import permutations
import mats as i
from exterior import coeffs
class C:
    def __init__(self,x=0,y=0):
        if isinstance(x,C):self.r,self.i=x.r,x.i
        else:self.r,self.i=x,y
    def __add__(self,o):
        o=C(o);return C(self.r+o.r,self.i+o.i)
    __radd__=__add__
    def __neg__(self):return C(-self.r,-self.i)
    def __sub__(self,o):return self+(-C(o))
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        o=C(o);return C(self.r*o.r-self.i*o.i,self.i*o.r+self.r*o.i)
    __rmul__=__mul__
    def __truediv__(self,o):return C(self.r/o,self.i/o)
    def conj(self):return C(self.r,-self.i)
    def sq(self):return self.r**2+self.i**2
def vals(n,t,x,y,e,u,v,z):
    c=i.c;s=i.s;q=s/(1+c);R=1+q*q
    w=i.w;beta=w/c;D=1+w+beta;alpha=2*beta*D
    zeta=c+(2*c+(c-1)/c)*w
    L=(1-zeta)*(n+t)**2/2+(1+zeta)*(n-t)**2/2+i.p*(x*x+y*y)
    r=n-t;T=n+c*t;A=T+s*x;B=T-s*x;F=A*B;H=F*L
    J=C(c*n+t,-s*y)
    m=u+v;d=u-v
    E=(1-d*s*t+C(c*x,y)*m+z*s**2*e).sq()
    W1=(m+d+J.conj()*z*2*s).sq()/4+(m-d-J*z*2*s).sq()/4
    Z=s*s*(1+s)**2/4*z.sq()
    P=F*((1+C(x,y)*m*(1/R)+d*s*r/2).sq()+(1/R)**2*e*(u.sq()+v.sq()))
    w1=[];w2=[];K=[]
    for g,h,l,zz in [(-q,1,q,1),(-1,q,-1,-q)]:
        a=g+J*u*h+v*B*zz
        b=l+u*A*h+J.conj()*v*zz
        w1.append(a);w2.append(b)
        K.append(r/(2*R)*(A*(a.sq()+s**2*e*u.sq()*h*h)+B*(b.sq()+s**2*e*v.sq()*zz*zz)))
    X=(K[0]+q*q*K[1])*beta/R
    Y=(q*q*K[0]+K[1])*beta/R
    det=(w1[0]*w2[1]-w1[1]*w2[0])/R
    prod=u*v
    ok=det-(s+u*(c*A-J)+v*(J.conj()-c*B)+prod*s**3*e)
    rel=n*n-t*t-x*x-y*y-e
    assert (ok.r%rel==ok.i%rel==0 if rel else ok.r==ok.i==0)
    assert r*r*F-(r*T-(2/R)*x*x)**2==(4/R)*x*x*((1/R)*(e+y*y+rel))
    hh=beta*s/2*(r*T-(2/R)*x*x)*(det+(z-prod)*s**3*e).r
    p=u.conj()*J.conj()*v*2*c
    L0=A*u.sq()+B*v.sq()+p.r;L3=p.i
    W2=((m+d).sq()*((m+d)*A+J.conj()*(m-d)*c).sq()+(m-d).sq()*(J*(m+d)*c+(m-d)*B).sq())/64
    assert 8*W2==L0**2+L3**2+(A*u.sq()-B*v.sq())**2
    return [H*(E+e*W1+e**2*Z),2*e*(w*P+Y-D*e),e**2,2*e*(X+alpha*hh),
            H*E*s**2/(4*D),-H*e*(u.sq()+v.sq()+2*z.r),H*e*L0,H*e*L3,-2*H*e]
def corona():
    ctx=fmpq_mpoly_ctx.get(('t','x','y','ur','ui','vr','vi','zr','zi'))
    t,x,y,a,b,c,d,h,j=ctx.gens()
    row=[C(1),C(a,b),C(c,d),C(h,j)]
    formulas=vals(1,t,x,y,1-t*t-x*x-y*y,*row[1:])
    A,P,T2,X,B,M,G,J0,Z=formulas
    alpha=i.alpha
    M=M*3*i.s**2
    formulas=[A,P+2*alpha*B,T2,B,M,G,J0,Z,alpha*A,alpha*P+X-2*alpha*B,
              alpha*T2,alpha*M,alpha*G,alpha*J0,alpha*Z]
    for k,mat in enumerate(i.v):
        p=[v.compose(t,x,y) for v in mat]
        w=sum(p[j]*row[j].sq() for j in range(4))
        m=4
        for r in range(4):
            for s in range(r+1,4):
                w+=2*(row[r].conj()*C(p[m],p[m+1])*row[s]).r;m+=2
        assert w==formulas[k],k

def exterior(f):
    n,t,x,y,tau=f.ctx.gens()
    relation=n*n-t*t-x*x-y*y-1
    ctx=fmpq_mpoly_ctx.get(('n','t','x','y','tau','ur','ui','vr','vi','zr','zi'))
    n0,t0,x0,y0,tau0,a,b,c,d,h,j=ctx.gens()
    vec=[C(1),C(a,b),C(c,d),C(h,j)]
    m=[[C(f.MM),C(*f.NN),C(*f.OO),C(f.C0*f.H)],
       [C(),C(f.UU),C(*f.WW),C(f.C1*f.H)],
       [C(),C(),C(f.VV),C(f.C2*f.H)],
       [C(),C(),C(),C(f.R*f.H)]]
    for k in range(4):
        for l in range(k):m[k][l]=m[l][k].conj()
    def lift(z):
        if isinstance(z,int):return z
        return z.compose(n0,t0,x0,y0,tau0)
    direct=vals(n0,t0,x0,y0,1,*vec[1:])
    expr=direct[0]+direct[1]*tau0+direct[2]*tau0**2+lift(f.H*(1-f.c)**2*f.F)*vec[3].sq()/2
    result=sum((vec[k].conj()*C(lift(m[k][l].r),lift(m[k][l].i))*vec[l]).r for k in range(4) for l in range(4))
    assert (result-expr)%lift(relation)==0
    det=C()
    for perm in permutations(range(4)):
        value=C((-1)**sum(perm[k]>perm[l] for k in range(4) for l in range(k+1,4)))
        for k in range(4):value*=m[k][perm[k]]
        det+=value
    assert det.i==0 and det.r==f.H*f.F*f.pp


if __name__=='__main__':
    for k in range(27):
        i.setparam(Q(k,26));corona()
    print('All 15 matrices at 27 annulus nodes verified from w1,w2.')
    for k in range(77):
        exterior(coeffs(Q(k,76),audit=True))
    print('All 77 exterior matrices and determinants verified from w1,w2.')
