"""Exact certificate for eleven game steps and twelve physical turns.

Run without arguments, with assertions enabled. Coordinates are numbered
0, 1, 2. Each explicit branch weight is in millionths. The last child
takes the remaining probability. Decimal displays are for orientation.
"""
from fractions import Fraction as F

assert __debug__

def N(*args):
    assert len(args)%2==1
    p=[F(w,10**6) for w in args[:-1:2]]
    p.append(1-sum(p))
    assert min(p)>0
    return list(zip(p, list(args[1::2])+[args[-1]]))

def profile(t):
    """Return the active resource ratios, payoff coefficients and depth."""
    if isinstance(t,int):
        assert 0<=t<3
        e=[F(i==t) for i in range(3)]
        return e,e,0
    a=[F(0)]*3
    b=[F(0)]*3
    depth=0
    for p,s in t:
        c,d,k=profile(s)
        depth=max(depth,k+1)
        for i in range(3):
            if c[i]:
                a[i]+=p/c[i]
                b[i]+=p*d[i]/c[i]
            else:
                assert d[i]==0
    return a,b,depth

def verify(t,lower):
    a,b,k=profile(t)
    x=[1/c for c in a]
    S=sum(x)
    B=sum(v*w for v,w in zip(x,b))
    r=3/S
    v=3/(3+S)
    assert v*S+(1-v)*3*r==3
    assert r*S==3
    W=(v+(1-v)*r)*B
    assert W>F(lower)
    assert k == 9 and W/3 > F("0.57280803")
    print(f"{k+2} game steps, {k+3} physical turns")
    print(f"Payoff > {lower}, success probability > 0.57280803")
    print(f"Approximate values: {float(W):.15f} and {float(W/3):.15f}")

def swap(t):
    if isinstance(t,int):
        return 2-t
    return [(p,swap(s)) for p,s in t]

A=N(403094,N(164258,2,1),
    148708,N(126951,N(978632,2,1),643246,N(978895,0,1),
             N(70782,0,N(939613,0,2))),
    N(52990,0,155708,N(946455,0,2),
      N(940998,0,N(54507,1,N(945483,1,0)))))
B=N(837236,N(856677,0,N(859270,N(860197,2,0),N(849423,2,N(996443,2,0)))),
    N(856628,0,N(859961,0,2)))
C=N(91643,N(63733,1,192131,N(75618,0,2),N(37737,0,N(37742,1,N(962264,1,0)))),
    N(29853,N(247172,1,2),
      N(194211,N(829859,1,2),
        305095,N(60267,0,160263,N(941572,0,2),
                 N(932334,0,N(58263,1,N(941721,1,0)))),
        N(128435,N(971518,2,1),629175,N(972008,0,1),
          N(77665,0,N(930230,0,N(65559,2,N(934933,2,0))))))))
D=N(204299,A,591402,N(500000,B,swap(B)),swap(A))
verify(N(634930,D,182535,C,swap(C)),'1.71842409')
