"""Integer certificates for predeclared tests. Run with standard Python 3.10+.

--counts CORRECT WRONG ABSTAIN   computes the final anytime product decision
                                 and the prespecified fixed-horizon rule, if applicable.
A running maximum cannot be reconstructed from aggregate counts.
"""
from fractions import Fraction as Q
from math import log
import argparse

if not __debug__:
    raise RuntimeError("Do not disable assertions.")

p0, r = Q("0.310103"), Q(1,3)
penalty = Q("3.45")
# p_star = (4-sqrt(6))/5. These squares enclose it without floating point.
lo, hi = Q("0.31010205144336"), Q("0.31010205144337")
assert 0 < 4-5*hi and (4-5*hi)**2 < 6 < (4-5*lo)**2
assert hi < p0 and 5*(1-lo) < penalty
assert 1-(1-3*hi)/(5*(1-hi)) < Q("0.979796")
eta = (r-p0)/(p0*(1-p0))
fc, fw, fa = (1+eta*(x-p0) for x in (1,1-penalty,0))
assert fc == r/p0 and fa == (1-r)/(1-p0) and fw > 0

def passes(c,w,a):
    left = pow(fc.numerator,c)*pow(fw.numerator,w)*pow(fa.numerator,a)
    right = pow(fc.denominator,c)*pow(fw.denominator,w)*pow(fa.denominator,a)
    return left >= 100*right

def binomial_tail(n,k,p):
    """Exact tail of a binomial with rational success probability."""
    u, v = p.numerator, p.denominator-p.numerator
    term = v**n
    total = 0
    for j in range(k):
        total += term
        term,rem = divmod(term*(n-j)*u,v*(j+1))
        assert rem == 0
    return 1-Q(total,(u+v)**n)

# (horizon, penalty, threshold, lower bound for ideal benchmark power)
fixed = [(6440,8,2085,".95010"),(6600,3,2137,".95161"),(7800,3,2517,".97777"),
         (15000,3,4838,None)] # Final row uses conditional total variation <= .001

def check():
    n,k = 12000,3903
    assert passes(k,0,n-k) and not passes(k-1,0,n-k+1)
    assert passes(3976,24,8000) and not passes(3975,25,8000)
    assert passes(19837,163,40000) and not passes(19836,164,40000)
    power = binomial_tail(n,k,r)
    assert Q("0.97068") < power < Q("0.97069")
    print("Anytime at 12,000 trials. k=3903 without errors. With 4000 answers at most 24 wrong.")
    print("Power at the horizon under ideal independent SEP:",float(power))
    print("Anytime at 60,000 trials and 20,000 answers: at most 163 wrong.")
    for n,j,k,low in fixed:
        if low is not None:
            v=binomial_tail(n,k,r)
            assert Q(low)<v<Q(low)+Q(".00001")
            print("Independent ideal benchmark, horizon",n,"tail",float(v))
    assert 2200-4*15>=2137>2200-4*16
    assert 5000-4*40>=4838>5000-4*41
    print("For fixed-horizon null bounds use check_horizon.cpp.")
    print("PASS")

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts",type=int,nargs=3,metavar=("CORRECT","WRONG","ABSTAIN"))
    args=parser.parse_args()
    if args.counts is None:
        check()
    else:
        if min(args.counts)<0:
            parser.error("use nonnegative counts")
        c,w,a=args.counts
        z=sum(n*log(f) for n,f in zip(args.counts,(fc,fw,fa)))
        print("Use only the predeclared rule. The anytime product below assumes ideal inputs.")
        print("Natural log of anytime product:",z,"Final product >=100:",passes(c,w,a))
        print("The final counts cannot detect an earlier crossing.")
        for n,j,k,low in fixed:
            if n==c+w+a:
                print("Fixed horizon", n, "delta =", "0" if low else ".001", "passes:", c-j*w>=k)
