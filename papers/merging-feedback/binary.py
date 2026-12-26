"""Integer enclosures for a noisy return bit and binary referee tests.

All assertions use rational or integer arithmetic. The printed decimal
approximations of probabilities are for reading only. Run without -O.
"""
from math import isqrt
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

S = 10**50
a = Q(2,3)
alpha, beta = Q(1,20), Q(1,5000)

def radical(r):
    assert 0 <= r <= 1
    h = isqrt(r.numerator*S*S//r.denominator)
    return Q(h,S), Q(h+1,S)

def fidelity(e):
    assert 0 <= e <= Q(1,2)
    if not e:
        return 0,Q(1),Q(1)
    # Derivative has the sign of this polynomial on [0,1/3].
    def upwards(t):
        u = a-t
        return e**2*u*u*(1-t*t) >= (1-e)**2*t*t*(1-u*u)
    x,y = Q(0),Q(1,3)
    for _ in range(160):
        t = (x+y)/2
        if upwards(t): x=t
        else: y=t
    assert upwards(x) and (not upwards(y) or e==Q(1,2))
    lo = (1+(1-e)*radical(1-y*y)[0]+e*radical(1-(a-x)**2)[0])/2
    hi = (1+(1-e)*radical(1-x*x)[1]+e*radical(1-(a-y)**2)[1])/2
    assert hi-lo < Q(1,10**45)
    return (x+y)/2,lo,hi

def tail(n,p,k=None):
    """Enclose P(X<k), P(X=k), P(X>k) for a binomial failure count."""
    if not p:
        assert k is not None
        return k,[(Q(i),Q(i)) for i in (int(k>0),int(k==0),0)]
    assert 0 < p < 1
    u,v = p.numerator,p.denominator-p.numerator
    mid = (n+1)*u//(u+v)
    mass = {mid:(S,S)}
    extra = 0
    for s in (1,-1):
        i=mid
        l=h=S
        while 0<=i+s<=n:
            t,b = ((n-i)*u,(i+1)*v) if s==1 else (i*v,(n-i+1)*u)
            assert 0<t<=b
            if h < 10**9 and t<b:
                # All later ratios on this side are at most t/b.
                extra += (h*t+b-t-1)//(b-t)
                break
            l,h = l*t//b, (h*t+b-1)//b
            i+=s
            mass[i]=(l,h)
    L=sum(l for l,h in mass.values())
    U=extra+sum(h for l,h in mass.values())
    if k is None:
        i=min(mass)
        m=0
        while 20*(m+mass[i][0])<L:
            m+=mass[i][0]
            i+=1
        k=i
    assert k in mass
    bounds=[]
    for j in (-1,0,1):
        seq=[v for i,v in mass.items() if (i>k)-(i<k)==j]
        bounds.append((Q(sum(l for l,h in seq),U),
                       Q(extra+sum(h for l,h in seq),L)))
    return k,bounds

def np_test(n,p,q):
    # Directions p,q = null, alternative failure probability.
    assert p>q>=0
    k,(lt,eq,_)=tail(n,p)
    left=(alpha-lt[1])/eq[1]
    right=(alpha-lt[0])/eq[0]
    assert 0<=left<=right<=1
    _,(_,eq1,gt1)=tail(n,q,k)
    return k,left,right,gt1[0]+(1-right)*eq1[0],gt1[1]+(1-left)*eq1[1],eq1[1]

_,flo,fhi=fidelity(Q(1,2))
assert flo**2-flo+Q(1,36)<=0<=fhi**2-fhi+Q(1,36)
assert flo>Q(97,100)
def verify(e,r,n,digits):
    t,lo,hi=fidelity(e)
    assert abs(Q(digits,10**8)-lo)<Q(1,2*10**8)
    assert abs(Q(digits,10**8)-hi)<Q(1,2*10**8)
    # Harder hypotheses at n, easier at n-1, by stochastic ordering.
    k,w,_,_,miss,mass=np_test(n,1-fhi-r,1-lo+r)
    before=np_test(n-1,1-flo-r,1-hi+r)[3]
    grid=10**12
    # The noiseless first row uses the all-pass test, without a tie coin.
    if e == r == 0:
        assert k == 1 and n == 104 and fhi**n <= alpha
        coin = 0
    else:
        coin = (w*grid)//1
    conservative=miss+(w-Q(coin,grid))*mass
    assert before>beta>conservative
    print('e',e,'radius',r,'t approx',float(t),'F approx',float(lo),'n',n,
          'k',k,'coin',f'{coin}/{grid}','miss <=',float(conservative),
          'previous miss >=',float(before))

for e,n,digits in [(0,104,100000000),(1,309,99874651),(5,707,99410315),
        (10,1493,98904912),(20,6404,98109316),(30,38128,97564399),
        (40,663013,97245509),(45,10818062,97166660)]:
    verify(Q(e,100),Q(0),n,digits)
for r,n in [(1,165),(10,279),(50,869),(100,4817),(140,1065699)]:
    verify(Q(0),Q(r,10000),n,100000000)
print('All noisy feedback and calibration thresholds verified.')


def deadlines():
    delta=Q(1,5)
    _,lo,hi=fidelity(Q(1,100))
    a0,a1=flo-Q(1,4),fhi-Q(1,4)
    b0,b1=lo-Q(1,4),hi-Q(1,4)
    vc0=a0/((1-delta)*b1+delta*a0)
    vc1=a1/((1-delta)*b0+delta*a1)
    def check(l,h,last):
        assert abs(l*10**8-last)<Q(1,2) and abs(h*10**8-last)<Q(1,2)
    check(vc0,vc1,97057146)
    print('Threshold for the elapsed-time parameter:',float(vc0))
    rows=[[97140452,97140452,97140452],[99327811,98584533,97097977],
          [99765283,98870461,97089736],[99852777,98927074,97088138]]
    for m,cost in enumerate([Q(0),Q(1),Q(6,5),Q(31,25)]):
        assert sum(delta**j for j in range(m))==cost
        for i,v in enumerate([Q(1),Q(99,100),Q(97,100)]):
            def value(a,b):
                q=Q(1,4)+(delta*v)**m*a
                q+=sum(delta**j*(1-delta)*v**(j+1)*b for j in range(m))
                assert q==Q(1,4)+a+sum((delta*v)**j*(v*((1-delta)*b+delta*a)-a)
                                      for j in range(m))
                return q
            l,h=value(a0,b0),value(a1,b1)
            check(l,h,rows[m][i])
            if i==0:
                assert (m<3 and h<Q(998,1000)) or (m==3 and l>Q(998,1000))
    want=Q(998,1000)
    check((want-fhi)/((1-delta)*(hi-fhi)),(want-flo)/((1-delta)*(lo-flo)),121587183)
    print('Deadline table, first threshold crossing and minimum expected cost verified.')

deadlines()
