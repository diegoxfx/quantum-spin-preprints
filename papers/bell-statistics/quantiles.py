"""Elementary rational checks of normal quantiles used in the asymptotic sample size comparison."""
from fractions import Fraction as Q
from math import factorial
if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
def atan(a,n):
    return sum((-1)**j*a**(2*j+1)/(2*j+1) for j in range(n))
# Machin formula, odd/even alternating truncations
p0=16*atan(Q(1,5),26)-4*atan(Q(1,239),27)
p1=16*atan(Q(1,5),27)-4*atan(Q(1,239),26)
v0,v1=Q(".39894228040143267793"),Q(".39894228040143267795")
assert 2*v0*v0*p1<1<2*v1*v1*p0
def tail(x):
    assert x>0 and x<4
    def I(n):
        return sum((-1)**j*x**(2*j+1)/(2**j*factorial(j)*(2*j+1)) for j in range(n))
    return (1-v1*2*I(49))/2,(1-v0*2*I(48))/2
def quantile(start,prob):
    lo=Q(start); hi=lo+Q('0.0000001')
    assert tail(lo)[0]>prob[1] and tail(hi)[1]<prob[0]
    return lo,hi
def alpha_power(K):
    y=Q(19,21)
    low=2*sum(y**(2*i+1)/(2*i+1) for i in range(230))
    high=low+2*y**461/(461*(1-y*y))
    lo,hi=K*low,K*high
    assert 0<lo<hi<5
    # Shorten denominators to avoid unwieldy powers
    lo=Q(int(lo*10**16),10**16)
    hi=Q(int(hi*10**16)+1,10**16)
    def exp(y,n):return sum(y**j/factorial(j) for j in range(n))
    return 1/(exp(hi,50)+2*hi**50/factorial(50)),1/exp(lo,50)
v=Q(3,16);a=Q(1,20);b=Q(1,5000)
za=quantile('1.6448536',(a,a));zb=quantile('3.5400837',(b,b))
L=[v*(x+y)**2 for x,y in zip(za,zb)]
assert Q('5.040665')<L[0]<L[1]<Q('5.040675')
for c,beta,z,ub,ratio in [(Q(15,17),Q(119,1500),'1.9827670','5.71910','1.135'),(Q(4,5),Q(3,20),'2.2047032','6.18798','1.228')]:
    K=1+(1-c*c)*((1+beta+2*c*beta)/(1+beta+c*beta))**2
    qa=quantile(z,alpha_power(K))
    U=[v*(x+y)**2 for x,y in zip(qa,zb)]
    assert Q(ub)-Q('.000005')<U[0]<U[1]<Q(ub)+Q('.000005')
    assert U[1]<Q(ratio)*L[0]
    print(c, float(K), [float(x) for x in U],float(U[1]/L[0]))
