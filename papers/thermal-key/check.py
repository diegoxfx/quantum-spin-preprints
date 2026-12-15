"""Interval certificates for the parity-key manuscript. Run with python-flint >= 0.8.
Integers and finite decimals are exact inputs. All analytic operations use Arb.
This checks inequalities, not the analytic arguments linking them to security.
"""
from flint import arb, fmpq, ctx
from fractions import Fraction
from dataclasses import dataclass

ctx.prec = 192

def need(ok, label):
    if not ok:
        raise ArithmeticError("inconclusive or false: " + label)

def R(x):
    if isinstance(x, arb):
        return x
    if isinstance(x, float):
        raise ValueError("please give decimal parameters as strings")
    z = Fraction(x)
    return arb(fmpq(z.numerator, z.denominator))

def box(a, b):
    return R(a).union(R(b))

def fmt(x, digits=12):
    return R(x).str(digits, radius=False)

S = R(2).sqrt()
LN2 = R(2).log()
A = 2-S

def h(a):
    need(0 < a and a < 1, "entropy domain")
    return -(a*a.log()+(1-a)*(1-a).log())/LN2

def d(a):
    return 1-h((1-a)/2)

def kl(a,b):
    need(0 < a and a < 1 and 0 < b and b < 1, "KL domain")
    return a*(a/b).log() + (1-a)*((1-a)/(1-b)).log()

def fg(t):
    return (((S*t).cosh()/(S*t.sinh())).log()/(2*t),
            ((S*t).sinh()/(S*t.cosh())).log()/(2*t))

class State:
    def __init__(self, t, k):
        self.t,self.k=t,k=R(t),R(k)
        g=(2*k*t).exp()
        self.V,self.X=(S*t).cosh(),(S*t).sinh()/S
        self.b,self.y=g*t.cosh(),g*t.sinh()
        self.D=self.V+1+2*self.b
        self.p,self.q,self.v=self.V/self.D,2*self.b/self.D,self.V/(1+self.V)
        self.x,self.u=t.tanh(),(S*t).tanh()
        self.margin1=(self.V-S*self.y)/(4*self.D)
        self.margin2=(self.b-self.X)/(4*self.D)
        self.margin0=1/(4*self.D)
        self.F=2*self.y/(1+self.V)
        self.B=self.F*self.x
    def rate(self,n,z=None):
        # Regroup successes after every binary comparison. q>1/2 here.
        q=self.q
        need(q>R('0.5'), "key label orientation")
        Q=1/(1+((1-q)/q)**n)
        E=1-Q
        Y=(2*q-1)/(n*(2*Q-1))
        if z is None:
            return Y*(Q*d(self.x**n)+E*self.v**n*d(self.u**n)-h(E))
        z=R(z)
        def chi(o):
            return d((o*o+(1-o*o)*z*z).sqrt())-d(o)
        leak=Q*chi(self.x**n)+E*(self.v**n*chi(self.u**n)+(1-self.v**n)*d(z))
        return Y*(d((2*Q-1)*z)-leak)
    def upper(self):
        need(self.F>1,"match fidelity larger than crossover")
        return 1-h(1/(1+self.F))

def enclose(name,fn,lower,upper,direction=1,steps=55):
    # Analytic uniqueness on the stated branch is established in the text.
    lo,hi=R(lower),R(upper)
    need(direction*fn(lo)<0 and direction*fn(hi)>0,name)
    for _ in range(steps):
        mid=(lo+hi)/2
        if direction*fn(mid)>0:
            hi=mid
        else:
            need(direction*fn(mid)<0,name+" midpoint")
            lo=mid
    ans=lo.union(hi)
    print(name,ans.str(17))
    return ans

def edges():
    t0=enclose("merger",lambda t:S*(S*t).tanh()-1/t.tanh()-2*fg(t)[0],1,2)
    print("k0",fg(t0)[0].str(16))
    tb=enclose("B=1 at return",lambda t:S*t.tanh()*(S*t).cosh()/(1+(S*t).cosh())-1,1,2)
    tc=enclose("B=1 at exit",lambda t:S*(t/S).tanh()*t.tanh()**2-1,1,2)
    print("couplings",fg(tb)[0].str(16),fg(tc)[1].str(16))
    need(t0<tb and fg(tc)[1]<fg(t0)[0]<fg(tb)[0]<R('.112611'),"coverage")
    for k0 in ['.119','.16','.18']:
        k=R(k0)
        a=enclose(k0+" a",lambda t:fg(t)[0]-k,'.4','1.38',-1)
        b=enclose(k0+" b",lambda t:fg(t)[0]-k,'1.39',9)
        c=enclose(k0+" c",lambda t:fg(t)[1]-k,'1.39',9)
        need(a<b and b<c,"crossing order")
        if k0=='.119':
            t=enclose(k0+" B=1, left",lambda t:State(t,k).B-1,1,2)
            need(a<t<b and R('1.755')<b<c<R('2.073'),"whole cold PPT interval")
        if k0=='.16':
            need(a<R('.889150')<R('.889151')<b<R('3.678')<c,"fixed coupling")
        if k0=='.18':
            need(b<R('6.39274')<c,"near endpoint")

def thermal():
    sharp=1-h(1/(1+S))
    need(R('.02133991')<sharp<R('.02133992'),"sharp constant")
    print("C2",sharp.str(17))
    for k,t,n,rmin,umax,rad in [
        ('.119',2,16,'.00074418','.007715','.000776'),
        ('.16','3.678',4,'.016709','.019959','.000037'),
        ('.18','6.39274',1,'.02118062','.021311','.00000016')]:
        s=State(t,k)
        need(all(x>S*R(rad) for x in (s.margin0,s.margin1,s.margin2)),"PPT ball")
        need(s.rate(n)>R(rmin) and s.upper()<R(umax)<sharp,"key interval")
        print("k,t",k,t,"q,x,u",fmt(s.q),fmt(s.x),fmt(s.u),
              "direct",fmt(s.rate(1)),"n",n,fmt(s.rate(n)),"upper",fmt(s.upper()))
        if k=='.119':
            need(s.rate(16,'.976')>R('.0008115'),"private noise improvement")
            print("private flip",fmt(s.rate(16,'.976')))
    # Every value in the original cold interval. Verify a slightly larger box.
    trials=[(Fraction(1755,1000),Fraction(2073,1000))]
    accepted=0
    while trials:
        a,b=trials.pop()
        s=State(box(a,b),'.119')
        if s.q>R('.5'):
            u=((1-s.q)/s.q)**32
            if u>0 and u<1 and s.x<1 and s.u<1 and s.rate(32)>R('.00004'):
                accepted+=1
                continue
        need(b-a>Fraction(1,10**8),"subdivision limit")
        m=(a+b)/2
        trials.extend(((a,m),(m,b)))
    print("uniform R32 > 0.00004, subintervals",accepted)
    s=State(2,'.16')
    need(17*s.V+8-24*s.y<-12,"explicit Schmidt-rank two direction")
    z=State(4,'.16')
    need(z.margin2<0,"cold distillable point")
    print("distillation witnesses",fmt(17*s.V+8-24*s.y),fmt(z.margin2))

def warm():
    a=R(1)/4
    A0,B0,eps=1579,543,R(1)/32
    U=1+eps+1/eps
    Z=A0*U**2-3*B0
    success=Z/(1024*12582)
    p0,r0=(A0*U**2-9*B0)/(4*Z),(A0*U**2-B0)/(4*Z)
    z0=S*(A0*(eps**2+eps**(-2)-1)-B0)/(8*Z)
    gap=(9*B0-3*A0-2*A0*eps)/(2*Z)
    w0=(p0+gap)/S
    need(success>R('.13358') and gap>R('.0000149'),"seed filter")
    print("filter",fmt(success),"gap",fmt(gap))
    for j in range(32):
        t=R('.88915')+box(j,j+1)/32000000
        s=State(t,'.16')
        delta=S*s.y-s.V
        P,T,Q,z,w=s.V-a*p0,1-a*r0,2*s.b-2*a*r0,s.X-a*z0,s.y-a*w0
        need(0<delta<a*gap and s.margin2>0,"warm NPT")
        need(0<a<s.D*success and 0<P<2*T and Q/2>w>abs(z),"separable residual")
        need(P>S*w,"residual slack")
    print("warm interval verified")

@dataclass(frozen=True)
class Design:
    k: str
    t: str
    nx: int
    ny: int
    n0: int
    c: str
    cut: str
    lam: int
    lh: int
    quota: tuple
    tau: int
    cap: str
    bits: int

DESIGNS=(
    Design('.16','3.678',1500000,300000,1200000,'.966','.5702',11500,4900,
           (306600,83800,27700,12000),90,'.265',512),
    Design('.119','2',30000000,5000000,65000000,'.948','.58185',53200,21700,
           (16477000,4349000,1306500,509500,244000),145,'.424',1024),
)

def finite(a):
    nx,ny,N=a.nx,a.ny,a.nx+a.ny+a.n0
    m,tau,ell=a.quota[-1],a.tau,a.bits
    n=2**len(a.quota)
    cap,cut,c=map(R,[a.cap,a.cut,a.c])
    d0=c-1/S
    need(0<d0 and c<1 and 0<tau<m,"parameters")
    ux,uy=R(a.lam)/nx,R(a.lam)/ny
    sec=(-4*ux).expm1()
    correction=(-A*ux).expm1()-A/4*sec
    u0=1+A/4*sec
    u1=-d0/4*sec+correction/2
    e=(-d0*uy).expm1()
    derivative=nx*u1/u0+ny*e
    need(correction<0 and u0>0 and u0+u1>0 and derivative<0,"test worst case at q=0")
    b0=-a.lam*cut-nx*u0.log()
    ph=(1-c**n)/2
    need(0<ph<cap<R('.5'),"phase cap")
    b1=(m-tau)*kl(cap,ph)
    bad=256*N*N*((-b0).exp()+(-b1).exp())
    bits=(m-tau)*(1-h(cap))-m.bit_length()*tau-60-ell
    trace=2*bad.sqrt()+R(2)**(-59)+(-LN2*(bits+1)).exp()
    print("N",N,"n,m,tau",n,m,tau,"key",ell,"slope",fmt(derivative),
          "b0,b1",fmt(b0),fmt(b1),"phase",fmt(ph),"surplus",fmt(bits),
          "eps",trace.str(10))
    need(trace < R('1e-10'),"unconditional security")
    s=State(a.t,a.k)
    q=s.q
    pl=(A+q*(1/S-s.x)+S*s.p*(1-s.u))/4
    f0=1-s.p-q/2
    need(0<f0<1 and 0<pl<1 and 4*pl+d0*q<cut,"honest mean")
    vx,vy=R(a.lh)/nx,R(a.lh)/ny
    sec=(4*vx).expm1()
    mg=1+pl*sec+f0*((A*vx).expm1()-A/4*sec)
    ex=[a.lh*cut-nx*mg.log()-ny*(1+q*(d0*vy).expm1()).log()]
    last=a.n0
    for limit in a.quota:
        prob=q*q+(1-q)**2
        total=last//2
        need(0<limit<total*prob,"quota less than its mean")
        ex.append(total*kl(R(limit)/total,prob))
        q=q*q/prob
        last=limit
    need(m*(1-q)<tau,"correctable mean")
    ex.append(m*kl(R(tau)/m,1-q))
    fail=sum((-b).exp() for b in ex)
    print("mean",fmt(4*pl+d0*s.q),"error mean",fmt(m*(1-q)),
          "exponents"," ".join(fmt(x,7) for x in ex),"fail",fail.str(10))
    need(all(b>0 for b in ex) and fail<R('.0004'),"honest completeness")

if __name__=="__main__":
    edges()
    thermal()
    warm()
    for a in DESIGNS:
        finite(a)
    print("PASS")
