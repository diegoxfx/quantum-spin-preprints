"""Supplement to qubit.tex. Run without -O so checks remain enabled."""
from certify import arb, witness

coherent = ('.04846', '.408', '.26095', '.10777')
grid = [28, 31, 36, 43, 54, 75, 100]


def f(x):
    if x == 1:
        return arb(2).log()
    return ((1+x)*(1+x).log()+(1-x)*(1-x).log())/2


def certify(left, right):
    r = arb(left)/100
    a = (1-r)/(1+r)
    b = 2*r/(1+r)
    def values(x):
        m = (a*a+b*b*x*x).sqrt()
        F = r*f(x)-(1+r)*(f(m)-f(a))
        if x == 1:
            return F
        d = r*x.atanh()-(1+r)*b*b*x*m.atanh()/m
        dd = r/(1-x*x)-(1+r)*b*b*(a*a*m.atanh()/m**3+b*b*x*x/(m*m*(1-m*m)))
        return F, d, dd

    if left == 28:
        assert values(arb(0))[2] > 0
        t = arb(0)
    else:
        lo, hi = arb(0), arb(999)/1000
        assert values(lo)[2] < 0 and values(hi)[2] > 0
        for _ in range(24):
            mid = (lo+hi)/2
            if values(mid)[2] < 0:
                lo = mid
            else:
                assert values(mid)[2] > 0
                hi = mid
        t = lo.union(hi)
    y, dy, _ = values(t)
    bound = (values(arb(1))-y-(1-t)*dy)*right/(6*arb(2).log()*left)
    print(left,right,t.str(7),bound.str(8))
    assert bound < arb('.013')


if __name__ == '__main__':
    for left, right in zip(grid, grid[1:]):
        certify(left, right)
    assert witness('.97315839808', coherent, False)<arb('-9.99e-14')
    assert witness('.97315839809', coherent)>arb('8.12e-14')
