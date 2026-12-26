"""Exact rational certificates for m=3 to n=4. Uses the standard library only."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')

m, n = 3, 4
L = Q(m*m, n*n)
R = n*n
p0 = Q(m**4*(1+n*n), n**4*(1+m*m))
p_reverse = Q(m*m*(1+m*m), n*n*(1+n*n))
alpha = (1/L-1)/(R*R-1)
lower = p0*(1+3*(R-1)*alpha**2*(1-alpha)+(R**3-1)*alpha**3)

def blocks(w):
    q = L*(1+(R-1)*w)
    r = 1-(1-Q(1,R))*w
    t = q*r - L
    # Off-diagonal entry divided by sqrt(3)
    return ((q**3,q*t,r*(q*r+2*t)),(r**3,r*t,q*(q*r+2*t)))

x, y = Q("0.01583472355636502"), Q("0.35858075607128126")
a, b, l = map(Q, ("0.27552666673924303","0.056482740942911135","0.00164014663630"))
lo, hi = Q("0.9920379719911"), Q("0.9920379719913")
for block0,block1 in zip(blocks(0),blocks(y)):
    A,B,C = [(1-x)*p+x*q for p,q in zip(block0,block1)]
    assert hi>A and hi>C and (hi-A)*(hi-C)>3*B*B

def test(w):
    (A,B,C),(D,E,F) = blocks(w)
    return (l*(A+6*a*B+3*a*a*C)+D+6*b*E+3*b*b*F)/(l*(1+3*a*a)+1+3*b*b)-lo

v0, v1, vm, v2 = [test(w) for w in (0,1,-1,2)]
c2 = (v1+vm)/2-v0
c3 = (v2-2*v1+v0-2*c2)/6
c1 = v1-v0-c2-c3
assert v0>0 and c3>0 and c2*c2<4*c1*c3
assert Q("0.5422076978770") < p0/hi < p0/lo < Q("0.5422076978772")
print("p0", p0, "reverse", p_reverse, "LOCC",lower,float(lower))
print("cubic", [float(s) for s in (v0,c1,c2,c3)])
print("h",float(lo),float(hi),"SEP",float(p0/hi),float(p0/lo))

assert lower==Q(2333,4335) and p_reverse==Q(45,136)
