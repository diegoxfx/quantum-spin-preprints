"""Finite tests for restricted and unrestricted Bell protocols."""
from fractions import Fraction as F
from math import factorial
if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
alpha, beta = F(1,20), F(1,5000)
S=10**38
def tails(n,p,k=None,ramp=False):
    a,b=p.numerator,p.denominator-p.numerator
    mode=(n+1)*a//(a+b)
    # w[i]=Pr(X=i)/Pr(X=mode), outward rounded.
    W={mode:(S,S)}
    extra=0
    for step in (-1,1):
        i=mode
        lo=hi=S
        while 0<=i+step<=n:
            num,den=((n-i)*a,(i+1)*b) if step==1 else (i*b,(n-i+1)*a)
            assert 0<num<=den
            if hi<10**8 and num<den:
                extra+=(hi*num+den-num-1)//(den-num)
                break
            lo,hi=lo*num//den,(hi*num+den-1)//den
            i+=step
            W[i]=lo,hi
    Zlo=sum(x for x,y in W.values())
    Zhi=sum(y for x,y in W.values())+extra
    if ramp:
        assert k in W
        # Upper and lower numerators for f_k(i) = min(1,(31/32)^(k-i)).
        u0=u1=S
        nl=sum(a for i,(a,b) in W.items() if i>=k)
        nh=extra+sum(b for i,(a,b) in W.items() if i>=k)
        for i in range(k-1,min(W)-1,-1):
            u0,u1=31*u0//32,(31*u1+31)//32
            nl+=W[i][0]*u0//S
            nh+=(W[i][1]*u1+S-1)//S
        return F(nl,Zhi),F(nh,Zlo)
    if k is None:
        k=max(W);r=0
        while (r+W[k][0])*20<Zlo:
            r+=W[k][0]
            k-=1
    assert k in W
    def prob(indices):
        vals=list(indices)
        return (F(sum(W[i][0] for i in vals),Zhi), F(extra+sum(W[i][1] for i in vals),Zlo))
    return k,prob(i for i in W if i>k),prob([k]),prob(i for i in W if i<=k)
def np(n,p):
    k,rt,mass,_=tails(n,F(1,4))
    l0=(alpha-rt[1])/mass[1];l1=(alpha-rt[0])/mass[0]
    assert 0<=l0<=l1<=1
    _,_,b,le=tails(n,p,k)
    lo=le[0]-l1*b[1];hi=le[1]-l0*b[0]
    assert lo>beta or hi<beta
    return lo>beta,k,float(lo),float(hi)


def witness(pf,pc,lo,n,k,r):
    assert np(lo-1,pc)[0] and not np(lo,pf)[0]
    def bounds(p):
        a,b=tails(n,p,k,True)
        c,d=tails(n,p,k+1,True)
        return r*a+(1-r)*c,r*b+(1-r)*d
    a=bounds(F(1,4))[1]; b=1-bounds(pf)[0]
    print('simple lower',lo,'achievable',n,'k',k,'weight',r,
          'size <=',float(a),'miss <=',float(b),'ratio',n/lo)
    assert 0<r<1 and a<alpha and b<beta

witness(F('.25189898651525'),F('.25189898651527'),1401756,1406666,352544,F('.4647'))
witness(F('.25124312220973'),F('.25124312220976'),3267877,3272910,819548,F('.2572'))
witness(F(1,3),F(1,3),804,1950,587,F('.3042'))
assert F(1406666,1401756)<F('1.00351')
assert F(3272910,3267877)<F('1.00155')

# Error correction factors used in the support estimate.
z=F('.36')
a,b,k=F('1.073'),F('.981'),F('2.15')
assert a*a*(1-z*z)>1
assert (1+a*z)**2<2*b*b
assert 1+a*z<k*(1-b*z) and k*z<1
assert a+b*b/2+k*k+a*a<F('7.4')
assert 1+4*F('7.4')<32 and 1+4/(z*z)<32

# Unrestricted local trials on prepared inputs.
def tester(n,y,b,d,C,P):
    t=F(y);d=F(d); C=F(C); P=F(P)
    assert C*C/(4*d)+2900<b+1
    assert (t*n).denominator==1
    assert n*(t*(F(1,b)-F(1,2*b*b))-(F(1,4)+d)/b)>3
    assert t<P
    v=2*n*(P-t)**2
    assert sum(v**i/factorial(i) for i in range(32))>5000
    print(n, int(t*n), 'verified', float(v))
assert sum(F(3**i,factorial(i)) for i in range(16))>20
tester(230000000,'.251762',66800,'.000881','15','.25189898')
tester(280000000,'.251119',51400,'.000559','10.4','.25124312')
