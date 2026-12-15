"""Further rigorous inequalities in the parity-key manuscript, using Arb."""
from check import S, R, LN2, State, need, box, fmt, h, fg, enclose
from fractions import Fraction
from math import comb

def re(t,k,er0,imean):
    a=State(t,k)
    r=a.q*(1+a.x)/2
    W=1-a.q
    g=(a.t/S).tanh()
    l=1/S
    need(r>R('.5') and g>l,"relative entropy hypotheses")
    probs=[(1-g)**2/4,(1-g*g)/2,(1+g)**2/4]
    b=[j-l for j in [-1,0,1]]
    def deriv(x):
        return sum(p*z/(1+x*z) for p,z in zip(probs,b))
    lo=R(0)
    hi=1/(1+l)-R("1e-30")
    need(deriv(lo)>0 and deriv(hi)<0,"root exists")
    for _ in range(128):
        c=(lo+hi)/2
        if deriv(c)<0:
            hi=c
        else:
            need(deriv(c)>0,"bisection")
            lo=c
    theta=lo.union(hi)
    v=[1+theta*z for z in b]
    need(probs[1]/v[1]<R('.25'),"comparison state")
    cost=1-h(r)+W*sum(p*z.log()/LN2 for p,z in zip(probs,v))
    w=a.q*(1-a.x*a.x).sqrt()
    I=2*h((1+w)/2)-h(a.q)-a.q*h((1+w/a.q)/2)-W
    print(k,t,"theta",fmt(theta),"ER",cost.str(17),"Icl",I.str(17))
    need(abs(cost-R(er0))<R('1e-9'),"ER")
    need(abs(I-R(imean))<R('1e-9'),"classical infimum")

def finite_copies():
    k=R('.119')
    tb=enclose("tb",lambda t:fg(t)[0]-k,'1.75','1.76',1,155)
    # Matrix comparison on [1.747, tb]. Bounds also hold a little beyond.
    for i in range(100):
        t=R('1.747')+box(i,i+1)*R('.000081')
        a=State(t,k)
        need(4<a.V+S*a.y<4*R('3.02'),"P comparison")
        need(R('.31')<a.b-a.X<R('.31')*R('3.02'),"Q- comparison")
        need(2*S+R('.31')<a.b+a.X<(2*S+R('.31'))*R('3.02'),"Q+ comparison")
        dp=S*(2*k*a.y+a.b)-(S*t).sinh()*S
        need(dp<0,"decreasing negative gap")
        need(a.rate(32)>R('0.00003'),"positive key in NPT examples")
    need(tb<R('1.7551'),"right endpoint")
    lam=R('.31')*(S-1)
    c=R('3.02')
    for n,wid in [(3,'.008'),(4,'.0019'),(5,'.00052'),(6,'.00014'),(8,'.000012'),
                  (10,'1e-6'),(12,'9e-8'),(16,'8e-10'),(20,'8e-12'),
                  (32,'9e-18'),(64,'1.9e-33')]:
        a=State(tb-R(wid),k)
        delta=S*a.y-a.V
        need(a.t>R('1.747') and 0<delta,"NPT left endpoint")
        ratio=delta/lam
        # The individual odd terms, without cancellation.
        cost=sum(comb(n,j)*ratio**j*c**(n-j) for j in range(1,n+1,2))
        need(cost<1,"n-copy obstruction")
        print("n",n,"width",wid,"max odd sum",fmt(cost,10))

if __name__=='__main__':
    q=S/(1+S)
    p=1-q
    er=1-h(q)+p*(2*q).log()/LN2
    need(R('.1159656357')<er<R('.1159656358'),"ER of reference")
    print("ER of reference",er.str(18))
    re('2','.119','.053410606','.007416265')
    re('3.678','.16','.110411595','.019930195')
    re('6.39274','.18','.115851127','.021310751')
    finite_copies()
    print("PASS")
