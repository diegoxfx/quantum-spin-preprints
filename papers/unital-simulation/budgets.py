"""Dimension bounds by rational enclosures, with no decimal arithmetic."""
from math import comb, isqrt
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Assertions are required.")

def binomial_bounds(L,s):
    """Bounds on b(L,s)^2. Every coefficient has the same denominator."""
    m=s.numerator
    n=s.denominator
    r=m+n
    scale=10**32
    total=sum(comb(L,j)*n**j*m**(L-j)*isqrt(r*j*scale**2//(L*n))
              for j in range(1,L+1))
    a=Q(total,scale*r**L)
    return a*a,(a+Q(1,scale))**2

def lower(L):
    return 1-binomial_bounds(L,Q(1))[1]

def upper(L,s):
    s=Q(s)
    return 1-min(binomial_bounds(L,s)[0],s/(1+s/L))

for L,s,lo,hi in [
        (2,'1.093','.271446','.293243'),(4,'1.126','.104419','.121343'),
        (5,'1.12','.073607','.085261'),(8,'1.0895','.037176','.041165'),
        (16,'1.0469','.016621','.017430'),(32,'1.0235','.008040','.008233'),
        (50,'1.0151','.005091','.005169'),(100,'1.0076','.002522','.002542')]:
    assert Q(lo)<lower(L)<upper(L,s)<Q(hi)
    print('L',L,'strict interval',lo,hi)

for eps,low,high,s,bits in [
        ('.1',5,5,'1.12',3),('.05',7,8,'1.0895',3),
        ('.02',14,15,'1.05',4),('.01',26,27,'1.0278',5),
        ('.005',51,52,'1.0145',6),('.001',251,252,'1.003',8)]:
    assert lower(low-1)>Q(eps)>upper(high,s)
    assert 2**(bits-1)<low<=high<=2**bits
    print('tolerance',eps,'dimension range',low,high,'exact qubits',bits)
