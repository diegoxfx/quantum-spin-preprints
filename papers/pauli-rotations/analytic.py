"""Analytic word and root checks complementing certify.py, Python 3 only."""
from fractions import Fraction as F
from itertools import product
from certify import ACTIVE, EDGES, SINGLES

def require(condition):
    if not condition:
        raise ArithmeticError("analytic certificate")

def fourth(word, probabilities, labels):
    total = 0
    for x in labels:
        row = {x:F(1)}
        for (i,j), p in zip(word, probabilities):
            swap = {i:j, j:i}
            new = {}
            for a, mass in row.items():
                b = tuple(sorted(swap.get(v,v) for v in a))
                require(a not in new and b not in new)
                if a == b:
                    new[a] = mass
                else:
                    new[a] = p*mass
                    new[b] = (1-p)*mass
            row = new
        total += sum(value**2 for value in row.values())
    return total

def check_words():
    h = F(1,2)
    for w in ACTIVE:
        # An exposed edge can be commuted to one of the two ends.
        inner = [i for i,e in enumerate(w)
                 if any(set(e)&set(a) for a in w[:i])
                 and any(set(e)&set(a) for a in w[i+1:])]
        for point in product([0,h,1], repeat=len(inner)):
            prob = [h]*len(w)
            for i,t in zip(inner,point):
                prob[i] = t
            C = 1+fourth(w,prob,EDGES)
            S = fourth(w,prob,SINGLES)
            if len(w) == 4:
                require(inner == [] and (C,S) == (F(81,16),F(5,2)))
            elif inner == [2]:
                x, = point
                require(C == F(61,16)+5*(x-h)**2 and S == F(9,4)+(x-h)**2)
            else:
                require(inner == [1,3])
                x,y = point
                u,v = (x+y)*h,(x-y)*h
                require(4*C == 27*u**4-54*u**3+82*u*u-56*u+28
                        +27*v**4+2*v*v*(27*u*(1-u)+13))
                require(2*S == 9*u*u-8*u+6+9*v*v)

def check_root():
    def P(t):
        return 972*t**5-2268*t**4+2052*t**3-790*t*t+33*t+36
    a,b = F(50260485,10**8),F(50260486,10**8)
    require(P(a)>0>P(b))
    # Extremal termwise bounds suffice on this narrow interval.
    def C4(x,y):
        return 27*x**4-54*y**3+82*x*x-56*y+28
    def S2(x,y):
        return 9*x*x-8*y+6
    require(F(2126,1000)<S2(a,b)/2<S2(b,a)/2<F(2127,1000))
    lower = C4(a,b)/4-F(61,16)
    upper = C4(b,a)/4-F(61,16)
    require(F(187,500)<lower/(F(9,4)-S2(a,b)/2))
    require(upper/(F(9,4)-S2(b,a)/2)<F(3,8))
    # Polynomial identity for the derivative condition.
    for i in range(6):
        t = F(i)
        Cprime = (108*t**3-162*t*t+164*t-56)/4
        Sprime = 9*t-4
        require(16*((S2(t,t)/2-F(9,4))*Cprime
                   -(C4(t,t)/4-F(61,16))*Sprime) == P(t))

if __name__ == '__main__':
    check_words()
    check_root()
    print('PASS')
