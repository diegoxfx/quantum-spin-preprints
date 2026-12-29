"""Exact certificate for Theorem 5.1. Python 3.10 or later."""
from fractions import Fraction as F
from functools import lru_cache


T = F(7,16)
W = F(531,1000)


@lru_cache(maxsize=None)
def circle(u):
    return (1-u*u)/(1+u*u), 2*u/(1+u*u)


@lru_cache(maxsize=None)
def discard(l):
    return max(F(0), 1-2*(1-l)**2)


def verify(l0, l1, i0, i1, w0, w1):
    r0, r1 = discard(l0), discard(l1)
    h1, b0 = circle(i0)
    h0, b1 = circle(i1)
    wh0 = w0*(h0 if w0 >= 0 else h1)
    wh1 = w1*(h1 if w1 >= 0 else h0)
    min_abs_w = max(F(0), w0, -w1)
    term = 2*h0*h0-1
    numerator = 2-4*wh1+term*(r0 if term >= 0 else r1)
    a0 = numerator/(1-2*min_abs_w**2 if numerator >= 0 else T)
    d0 = a0*(r0 if a0 >= 0 else r1)
    if d0 >= l1 or (d0 >= 0 and 23*(1-d0/l1)**2 <= 7*(1-d0)):
        return 1
    c1 = (l1/(1-l1))**2
    g1 = 2-2*wh0+2*W*b1
    if c1 <= 1 and c1*b1 <= h0 and 2*c1*max(0, w1-r0*h0) <= F(7,5)*(1-r1):
        gain = w0-r1*h1
        g1 = min(g1, 2-2*wh0-2*gain*(b0 if gain >= 0 else b1))
    j0 = a0/(l1 if a0 >= 0 else l0)
    excess = g1-j0*(2-r1*j0)*(T if j0 >= 0 else 1-min_abs_w**2)
    if excess <= 0:
        return 2
    slack = (1-r1)*max(0, 2-F(99,70)*(h1+b1))
    if c1*excess <= slack:
        return 3
    return 0


def main():
    assert F(99,70)**2 > 2
    assert F(7,5)**2 < 2
    assert W**2 > F(9,32)
    assert 2*(1-F(2,7))**2 >= 1
    assert 4*(1-F(11,20))**3 < T
    queue = [(F(2,7), F(11,20), F(0), F(1), -W, W, 0)]
    counts = [0]*4
    depth = 0
    while queue:
        l0, l1, i0, i1, w0, w1, n = queue.pop()
        result = verify(l0, l1, i0, i1, w0, w1)
        counts[result] += 1
        depth = max(depth, n)
        if result:
            continue
        assert n < 20, (l0, l1, i0, i1, w0, w1)
        l, i, w = (l0+l1)/2, (i0+i1)/2, (w0+w1)/2
        for lo_l, hi_l in ((l0, l), (l, l1)):
            for lo_i, hi_i in ((i0, i), (i, i1)):
                for lo_w, hi_w in ((w0, w), (w, w1)):
                    queue.append((lo_l, hi_l, lo_i, hi_i, lo_w, hi_w, n+1))
    assert sum(counts[1:]) == 7*counts[0]+1
    print(f"Terminal boxes {counts[1:]}, maximum depth {depth}, total {sum(counts[1:])}")


if __name__ == "__main__":
    main()
