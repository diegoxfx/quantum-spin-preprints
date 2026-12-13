"""Finite checks for PPT-assisted distillation and thermal activation.

Run with Python 3.12 and python-flint 0.9.0, with assertions enabled.
The comparisons are strict comparisons of enclosing Arb balls.
"""
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Run without -O or PYTHONOPTIMIZE")

ctx.prec = 240
R = arb(1061) / 518
P = arb(25) / 2097
LOG2 = arb(2).log()
M = 4096
EPS = arb("1e-5")


def cover(left, right, n):
    a, b = arb(left), arb(right)
    for j in range(n):
        yield (a + (b - a) * j / n).union(a + (b - a) * (j + 1) / n)


def entropy(t):
    assert 0 < t < 1
    return -(t * t.log() + (1 - t) * (1 - t).log()) / LOG2


def crossings():
    for first, lo, hi in [(True, ".98996500", ".98996502"),
                          (False, ".97030704", ".97030705")]:
        for u, sign in [(arb(lo), -1), (arb(hi), 1)]:
            if first:
                gap = R**u * (arb(15)**u - 3) - 2 * (3 * arb(5)**u - arb(3)**u)
            else:
                gap = (R**u * (arb(4*M+3)**u - 3)
                       - 2 * (1 + 2 * arb(3*M)**u - arb(2*M+1)**u))
            assert sign * gap > 0
    print("Both activation thresholds bracketed")


def rates():
    assert M * P > 48
    length = (6 - 2*P)*M + 4 + 2*P
    q = length / (60*M + 30)
    a = ((3 + P)*(M + 1) - 1) / length
    b = 1 / length
    assert arb(".0996068") < q < arb(".0996069")
    assert arb(".5039891") < a < arb(".5039892")
    s, n = a + b, 128
    sn = 1 / (1 + ((1 - s)/s)**n)
    xn = ((a - b)/s)**n
    gain = sn * (1 - entropy((1 + xn)/2)) - entropy(sn)
    y = q * (2*s - 1) / (n * (2*sn - 1)) * gain
    cap = 1 - entropy((1 + P)/2)
    assert arb("2.4779e-6") < y < arb("2.4780e-6")
    assert cap < arb(".000102527")
    assert 1 / (2 * LOG2 * (1 - P**2)) < arb(".722")
    for z in cover(1, 2, 4096):
        t = z.tanh()
        sn = (1 + t)/2
        gain = sn * (1 - entropy(z/96)) - entropy(sn)
        assert arb(".099") * 4 * gain / (9*z*t) > arb(".016")
    print("Seven rounds", y.str(15), "upper bound", cap.str(15))
    print("Quadratic rate bound on 4096 closed intervals")


def temperature_band():
    # Divide all weights by (3M)^u. T, W denote the two row sums.
    for u in cover(".98", ".99", 16384):
        r = R**u
        p = (r - 2)/(r + 2)
        s, v = 2/(r + 2), r/(r + 2)
        z = (arb(1)/(3*M))**u
        x = [(arb(2*M+1)/(3*M))**u, z, arb(1), arb(1)]
        y = [(arb(4*M+3)/(3*M))**u, z, z, z]
        T, W = sum(x), sum(y)
        Z, L = 6*T + 3*W, s*T + v*W
        assert arb(".00475") < p < arb(".00834")
        assert (P - p)/(P + arb(1)/3) > 12*EPS and p/3 > arb(2).sqrt()*EPS
        for xi, yi in zip(x, y):
            g, h = T - 2*xi, W - 2*yi
            assert (g + h)/(4*Z) > arb(".0000144")
            assert (4*g - 2*h)/(4*Z) > arb(".0000144")
        assert arb(".09966") < L/Z < arb(".09976")
        assert (s*x[0] + v*y[0])/L > arb(".50129")
        assert (s*x[1] + v*y[1])/L < arb(".00005")
        assert T*W/(L*Z) < arb(".10")
        assert (s + EPS)/6 < arb(".17") and (v + EPS)/3 < arb(".17")
    assert arb(".0000144") > arb(2).sqrt()*EPS
    q, a, b = arb(".0996"), arb(".50126"), arb(".000078")
    assert arb(".09966") - 2*EPS > q
    assert arb(".27")*EPS/q < arb(".000028")
    assert arb(".50129") - arb(".000028") > a
    assert arb(".00005") + arb(".27")*EPS/q < b
    sn = 1 / (1 + ((1 - a)/a)**512)
    xn = (1 - 2*b/a)**512
    rate = q * (2*a - 1)/512 * (sn * (1 - entropy((1 + xn)/2)) - entropy(sn))
    assert rate > arb("1e-7")
    print("Temperature band on 16384 closed intervals, lower bound", rate.str(15))


if __name__ == "__main__":
    crossings()
    rates()
    temperature_band()
    print("PASS")
