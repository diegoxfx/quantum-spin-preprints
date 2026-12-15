"""Directed interval proof for the readout transitions. Requires python-flint."""
from check import R, S, LN2, State, h, d, enclose, need, fmt, box, fg

def balance(t):
    V=(S*t).cosh()
    return (1+1/V)/(2*t.tanh()**2)

def f1(t):
    return ((1+(S*t).cosh())/(2*t.sinh()*t.tanh())).log()/(2*t)

def crit(t):
    return S*(t/S).tanh()-2/t.tanh()+t.tanh()-2*f1(t)

def switch(t):
    z=(S*t).tanh()/S; x=t.tanh()
    r=balance(t)
    return (1+z)*(z-r)-r*(1-x)*(1+r*x)

def reverse(a):
    return a.p*a.u*a.u/a.q

def upper(a):
    g=a.q*a.x*a.x; b=1-a.q
    need(g>b,"positive branch")
    return (g+b)*(1-h(g/(g+b)))

def alternate(a,n):
    # Evaluate b-y as exp((2*k-1)*t) to avoid interval cancellation.
    w=1/a.V; z=a.u/S; r=a.b*w
    fsmall=((2*a.k-1)*a.t).exp()*w
    f=fsmall/(2*(1+r))
    P=(1+z)/(2*(1+r))
    q=P+f
    x=1-2*f/q
    u=abs((2*r-fsmall-1+z)/(2*(1+r)*(1-q)))
    ps=(1+r)/(1+w+2*r)
    E=((1-q)/q)**n
    Q=1/(1+E)
    Y=(2*q-1)/(n*(2*Q-1))
    return ps*Y*(Q*d(x**n)+(1-Q)*d(u**n)-h(1-Q))

def lower(q,x,n):
    # Lower envelope uses Q>=1/2, Y>=(2q-1)/n, and discards mismatch gain.
    need(q>R('.5') and x>0,"orientation")
    Q=1/(1+((1-q)/q)**n)
    term=Q*d(x**n)-h(1-Q)
    need(term>0,"advantage")
    return (2*q-1)*term/n

def universal():
    t=R(2); r=R('.64'); x=t.tanh(); z=(S*t).tanh()/S; w=1/(S*t).cosh()
    q=2*r/(1+w+2*r)
    rate=lower(q,x,64)
    # Monotone bounds for r=b/V <= .64 and t >= 2
    P=(1+z)/(2*(1+r))
    f=r*(1-x)/(2*(1+r))
    ps=(1+r)/(1+w+2*r)
    alt=[]
    for j in range(128):
        qlo=P+j*f/128
        fhi=(j+1)*f/128
        xlo=(P-fhi)/(P+fhi)
        alt.append(ps*lower(qlo,xlo,64))
    print("universal t>=2: parity",fmt(rate),"XX,YZ",fmt(min(alt)))
    need(rate>R('.00000449193') and all(x>R('.00000462054') for x in alt),"universal 64")

def run():
    tcrit=enclose("first tangency t",crit,2,'2.02')
    kcrit=f1(tcrit)
    print("coupling at tangency",kcrit.str(17))
    td=enclose("sharp union t",switch,'1.74','1.75')
    print("coupling at union boundary",f1(td).str(17))
    need(kcrit>0 and R('1.74')<td<2<tcrit,"order")
    need(S*(R('1.74')/S).tanh()*R('1.74').tanh()**2>1,"t_R below union boundary")
    need(R('1.74').tanh()>R('.5'),"switch monotonicity")
    for kval in ['.119','.16']:
        k=R(kval)
        left=enclose(kval+" parity onset",lambda t:State(t,k).B-1,1,2)
        right=enclose(kval+" parity ends",lambda t:State(t,k).B-1,2,9,-1)
        back=enclose(kval+" reverse onset",lambda t:reverse(State(t,k))-1,2,9)
        need(left<right<back,"cooling order")
        if kval=='.119':
            need(R('3.879')<right<back<R('3.936'),"gap cover")
            rates=[]
            for i in range(570):
                t=R('3.879')+box(i,i+1)*R('0.0001')
                a=State(t,k)
                need(a.b<a.X,"NPT on full gap")
                rates.append(alternate(a,8))
            print("XX,YZ 3.879..3.936, n=8",min(v.lower() for v in rates).str(16),
                  "sample 3.9",alternate(State('3.9',k),8).str(18))
            need(all(v>R('.00630') for v in rates),"uniform .119")
    for t,k,est in [('2','.119','.00503116016'),('3.678','.16','.0197790676'),
                    ('6.39274','.18','.02131006417')]:
        U=upper(State(t,k))
        print(k,t,"dominated auxiliary",U.str(17))
        need(abs(U-R(est))<R('1e-10'),"converse")
    universal()
    print("PASS")

if __name__=="__main__":
    run()
