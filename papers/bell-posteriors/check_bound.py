"""Rational certificate for single-copy local Bell crossing at p = 2977377/10000000.

Run with Python 3.10 or later: python -B check_bound.py
All tests use exact fractions. Only the final decimal display is rounded.
"""

from fractions import Fraction as F
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O or -OO to enable all certificate checks.")


# Univariate polynomials in ascending powers.
class Poly(tuple):
    def __new__(cls, *coefficients):
        return super().__new__(cls, map(F, coefficients or (0,)))

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        result = [F(0)] * max(len(self), len(other))
        for terms in (self, other):
            for i, c in enumerate(terms):
                result[i] += c
        return Poly(*result)

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-c for c in self))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return Poly(*(c * other for c in self))
        result = [F(0)] * (len(self) + len(other) - 1)
        for i, a in enumerate(self):
            for j, b in enumerate(other):
                result[i + j] += a * b
        return Poly(*result)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        product = Poly(1)
        for _ in range(n):
            product *= self
        return product

    def __call__(self, x):
        value = F(0)
        for c in reversed(self):
            value = value * x + c
        return value

    def diff(self):
        return Poly(*(i * c for i, c in enumerate(self) if i))

    def integral(self, start=0):
        primitive = Poly(0, *(c / (i + 1) for i, c in enumerate(self)))
        return primitive - primitive(start)


x = Poly(0, 1)


def bernstein(coefficients):
    """Power basis to Bernstein basis on [0, 1]."""
    n = len(coefficients) - 1
    return [sum(coefficients[k] * F(comb(j, k), comb(n, k)) for k in range(j + 1))
            for j in range(n + 1)]


def halves(rows):
    """de Casteljau subdivision along the row index at the midpoint."""
    left, right = [], []
    while rows:
        left.append(rows[0])
        right.append(rows[-1])
        rows = [[(a + b) / 2 for a, b in zip(u, v)] for u, v in zip(rows, rows[1:])]
    return left, right[::-1]


def certify(rows, *, square=False, strict=False, depth=0):
    """Count accepted cells. On a square alternate axes after each bisection."""
    if all(min(row) >= 0 for row in rows):
        if not strict or (rows[0][0] > 0 and rows[-1][0] > 0):
            return 1
    if depth >= 14:
        raise AssertionError("Bernstein sign not certified")
    return sum(certify(list(zip(*part)) if square else part, square=square,
                       strict=strict, depth=depth + 1) for part in halves(rows))


def check(label, poly, lo=0, hi=1, *, strict=False):
    """Prove nonnegativity (or positivity) on the specified closed interval."""
    assert lo < hi
    scaled = poly(Poly(lo, hi - lo))
    cells = certify([[c] for c in bernstein(scaled)], strict=strict)
    print(f"{label}: {cells}")


def check_square(label, table):
    # Transform both axes, retaining the original order of the variables.
    for _ in range(2):
        table = [bernstein(column) for column in zip(*table)]
    print(f"{label}: {certify(table, square=True)}")


# Parameters. b is the main slope, bp the auxiliary slope used at visits.
p, r0, K, bp = map(F, (".2977377", ".44", "0.919885", ".70"))
L = 1 - 2*p
b = F(59549,80902)
a, theta, bR, tau = map(F, (".08425554", ".493", ".0694279", ".02285735"))
b0, c0 = map(F, ("1.22599789", "1.24416352"))
Bc, xi, xi2, eta = map(F, (".80530605", ".0174", ".001", ".085"))
ell1, r1 = a/(1-theta), bR/(1-tau)
gamma = (2 - b0 - ell1 + r1)/4
lam = a + bR
h1 = ell1 + r1
delta = 1 - lam/h1
d = delta + F("1e-7")
alpha = 1/(1-d)
v = lam/delta


def parameters():
    assert p == F(2977377, 10000000) and L > 0 and 0 < r0 < 1 and bp > 0
    assert 0 < bR <= a and 0 < tau <= theta <= F(1, 2)
    assert 0 < gamma < F(1, 2) and gamma - a/(2*theta) >= a
    assert 1 - 2*gamma - 3*bR/(1+3*tau) >= ell1 + 2*bR
    assert b0 == 2 - 4*gamma - ell1 + r1
    assert 2 - 4*gamma + 4*r1 - (b0 + 2*r1) == h1
    assert lam < delta < d < 1 and lam/(1-delta) == h1
    assert (a*theta + bR*tau)*(1-v) >= lam**2
    assert 0 < eta and 1 - 5*eta > v


def phase():
    s = x
    D = (c0 + 2*r1)/b0
    k = (D-1)/(2*r1)
    assert min(k, D, c0) > 0 and D == 1 + 2*k*r1
    n = 2*k*bR - tau
    g, h = 1 - tau*s, 1 - theta*s
    # A and V are the numerators of A_s and V(s) over g. L_s = ell/A.
    A = c0*g + 2*bR*s
    V = g + 2*k*bR*s
    ell = 2*bR*V - tau*A
    assert all(0 <= ell(t) <= A(t) for t in (0, 1))
    C = g*h + s*(a*g + bR*h)
    price = (2-4*gamma)*g*h + s*(bR*h - a*g)
    check("Passive phase price", V*price - A*g*h)
    # m0 is the numerator over A. Both tests clear positive denominators.
    m0 = s*A + 2*bR*D**2*g
    phase0 = C*m0 - s*h*A**2
    phase1 = phase0*(A+ell)**3 + C*(n*s*A**2 - ell*m0)*(6*A**2 + 3*A*ell + ell**2)
    check("Phase curvature at zero", phase0)
    check("Phase curvature at one", phase1)


def beta(t):
    coeffs = Poly(1, ".49094452", ".32675815", ".08734903", "-.06756807",
                  ".99132366", "-.02639332", "-1.68829485", "-.89184246",
                  "2.02657025", "2.92251113", "-3.50813002")
    return (1-t)*coeffs(t)+F(".00285")*t*(1-t)**2*(1+4*t**4)


def projection():
    def data(t):
        g, h = 1 - tau*t, 1 - theta*t
        D = gamma*g*h
        q = h*((1-gamma)*g + bR*t)
        return D, q, q + a*g*t  # q, m have the common denominator D.

    cut, edge = F(".938"), F(".345")
    assert 1 - edge**2 >= cut**2
    # First use x = sqrt(1-r^2), then x = r.
    D, q, m = data(1-x**2)
    den = m - D + x*(q-D)
    test = (1-beta(1-x**2))*D*den - m*D + F(1, 4)*x**2*((m+D)**2 - (q-D)**2)
    check("Projection, first branch", test, edge)
    q1 = (1-gamma+r1)/gamma
    m1 = q1 + ell1/gamma
    assert (1+m1)*(1-cut)/2 + (q1-1)*edge/2 <= 1
    D, q, m = data(x**2)
    check("Projection, second branch", (D+m)*(1-x) - 2*beta(x**2)*D, cut)


# Dlow[i][j] is the coefficient of t^i s^j in the radial lower bound.
Dlow = [
 Poly(*'-0.00173940191140 0.10788246861352 0.00512935665700 -0.00046011203014 0.01027144028597 -0.00569947540456 0.00277372703581 -0.00015022889380 -0.00021456258008 0.00025435948315 -0.00012538972712 0.00003676410492'.split()),
 Poly(*'-0.00933031248173 0.02714753106555 -0.00817149095381 0.00109606346077 -0.00056810732719 -0.00011814989226 -0.00003042050778 -0.00017337941295 0.00019296031973 -0.00020462939777 0.00010492902018 -0.00002916812271'.split()),
 Poly(*'-0.01538161748165 0.02020755767403 -0.00803898260524 0.00036585441178 0.00072076977685 -0.00150420679262 0.00124479113099 -0.00103002658961 0.00063096380966 -0.00031927895757 0.00010437198640 -0.00001942415747'.split()),
 Poly(*'-0.01158786332250 0.02690078682541 -0.03413935209510 0.04612815808549 -0.05838869004482 0.06129358133876 -0.05489230851835 0.04118322328563 -0.02483028959242 0.01102907746262 -0.00314036841974 0.00042138094059'.split()),
 Poly(*'0.03220611296103 -0.20299826086096 0.56048190053517 -0.97729858103329 1.27495965348004 -1.35441226266815 1.21345708389038 -0.91317034214718 0.55195481763385 -0.24619675854728 0.07038521628041 -0.00950107248040'.split()),
 Poly(*'-0.54233186580965 2.91921267072669 -7.61226364245291 13.09888977670136 -17.05209170649554 18.10022988516782 -16.21606560597019 12.20805586308286 -7.38591824823298 3.29883374558364 -0.94460712195151 0.12772631853979'.split()),
 Poly(*'4.71684433702683 -25.58019069284974 66.89162466995953 -115.14159730487400 149.83577703156001 -158.98547194818130 142.40277255340982 -107.21150101359608 64.88802880032019 -29.00087861494595 8.31142631214743 -1.12491058278586'.split()),
 Poly(*'-28.84628301599495 156.22438596112582 -408.11484268444468 701.95166203151712 -912.86234578832477 968.06859928765471 -866.75138146527286 652.44670980246667 -394.92329730929254 176.56671594445331 -50.62879467396924 6.85658180931866'.split()),
 Poly(*'126.52878536911757 -684.78718440128785 1787.53396524164282 -3072.07443886113424 3992.07402665899644 -4230.64316203607905 3785.85010356269322 -2848.85707344199773 1724.23924669915618 -770.98642928422908 221.13576502412141 -29.95969454244413'.split()),
 Poly(*'-407.63047580849144 2204.10472140030060 -5747.92038595450595 9868.96067712814875 -12812.87111311878834 13567.66178805113304 -12133.18329995440763 9125.96475025314066 -5522.02964649653768 2469.05297272894177 -708.26271766577486 95.97796139733241'.split()),
 Poly(*'976.63851950649223 -5275.23965022104676 13741.56353722747008 -23567.51154974439851 30565.65655447257450 -32335.87189280430903 28894.29029919069944 -21719.95260354791753 13137.64583739713271 -5873.23324373237028 1684.76670952016639 -228.33115983385690'.split()),
 Poly(*'-1747.76977496789732 9428.85722157593955 -24529.59108093860777 42015.45916765882430 -54425.72261279611121 57515.44138570149516 -51346.76821827938693 38570.15045171187376 -23318.53194686937422 10421.84648162845951 -2989.26645100001770 405.13559689418520'.split()),
 Poly(*'2326.36334928110227 -12532.44958838365710 32555.03448232967276 -55679.33584316078486 72025.59137747180648 -76019.99596544906672 67795.04250966791005 -50883.39558245874650 30744.89325101116992 -13736.05443141921751 3939.18025830995157 -533.85364409138629'.split()),
 Poly(*'-2269.95157954342312 12208.46497088845717 -31658.77418598790609 54054.37180287914816 -69812.61791865767736 73579.92484326785780 -65539.93418348820705 49143.99798364834714 -29673.65536248489661 13251.66607126066083 -3799.34895308161686 514.85083863652380'.split()),
 Poly(*'1576.89936704266620 -8464.86646828496669 21907.21447049746712 -37331.31575896970025 48126.75592011786648 -50641.91099292595027 45046.52955094888603 -33740.72880605858518 20357.01180601411033 -9086.35441457998058 2604.33273875099576 -352.86036876691679'.split()),
 Poly(*'-738.50705970327533 3955.51052252669888 -10213.21789836265452 17364.63269126210071 -22339.41533409411568 23463.55420015073832 -20838.57568534575330 15589.27368202005528 -9397.16017567763265 4191.92416559586309 -1201.05310530536849 162.69812665924917'.split()),
 Poly(*'209.08897385130831 -1116.95392737211000 2876.16304366520944 -4877.21064861604827 6259.35846695813143 -6560.43743662203269 5816.14654842045547 -4344.95457003597312 2616.46046620904326 -1166.36524492619174 334.04004677600420 -45.23898576412971'.split()),
 Poly(*'-27.05545344224581 144.06996722996024 -369.77361606109594 625.08482372761569 -799.96725713499973 836.39647003280015 -739.99647250882697 551.93300329254350 -331.98064747464400 147.87506314957051 -42.32970093764801 5.73103175100127'.split()),
]
def radial():
    assert len(Dlow) == 18 and all(len(row) == 12 for row in Dlow)
    t = x
    g = b*t + xi*t*(1-t) + xi2*t*(1-t)**2
    f = t + eta*t*(1-t)
    assert g(0) == f(0) == 0 and g(1) == b and f(1) == 1

    def radial_part(poly):
        return poly.diff() + 2*t*poly.diff().diff()

    beta_R = radial_part(g)
    W = (delta/lam)*radial_part(f)
    check("Radial W > 1", W-1, strict=True)
    s = x
    J = (1-theta*s)*(1-tau*s)
    P = s*(a*(1-tau*s) + bR*(1-theta*s))
    T = J + P
    # Clear W(t)T(s)-J(s) > 0. Rows index powers of t, columns powers of s.
    test = [[F(0)]*14 for _ in range(19)]

    def accumulate(left, right, factor, i=0, j=0):
        for h, c in enumerate(left):
            for l, e in enumerate(right):
                test[i+h][j+l] += factor*c*e

    accumulate(W, P, Bc**2)
    accumulate(Poly(1), J, -Bc**2)
    accumulate(beta_R, J, 2*Bc)
    accumulate(beta_R**2, T, -1)
    curvature = [[F(0)]*18 for _ in range(27)]
    diagonal = [F(0)]*29
    for i, row in enumerate(Dlow):
        for j, coef in enumerate(row):
            accumulate(W, T, -coef, i, j)
            accumulate(Poly(1), J, coef, i, j)
            gij = coef/(2*i+1)
            diagonal[i+j] += gij
            # G_22(y,t) - G_12(t,y) at y = tu, in powers of t and u.
            if j >= 2:
                curvature[i+j-2][i] += j*(j-1)*gij
            if i*j:
                curvature[i+j-2][j-1] -= i*j*gij
    check_square("Radial lower bound", test)
    check_square("Radial curvature", curvature)
    C = lam*alpha*(t+g)**2 - 2*Poly(*diagonal).integral()
    c1, CQ, F4 = C[1], C(1)-C[1], 4*C[2]/gamma
    assert C(0) == 0 and min(c1, CQ, F4) > 0
    check("Convex terminal penalty", C.diff().diff())
    check("Fourth-order estimate", -Poly(*C[3:]), 0, F(".32")**2)
    return c1, CQ, F4


def recovery():
    r = x
    B = beta(r**2)
    mu = -B.diff()
    assert B(0) == 1 and B(1) == 0 and mu(0) == 0
    check("Positive mu/r", Poly(*mu[1:]), strict=True)
    check("Convexity of 1/sqrt(mu)", 3*mu.diff()**2 - 2*mu*mu.diff().diff())
    G = (1-r)*mu
    A, C = 1-B, r*G
    R = A+C
    gstar = G*(1-r)
    check("Recovery A", A-F(".10"), r0)
    check("Recovery C/A", F("1.25")*A-C, r0)
    check("Recovery slope", F(".8")*R-gstar, r0)
    check("Recovery gain", F(".2")*R-A*C, r0)
    for end, coeff, loss in [(".2", ".53", ".22"), (".1", ".52", ".055")]:
        z, c, e = map(F, (end, coeff, loss))
        check(f"Recovery up to z = {end}", c*r**2 - A, 0, z)
        assert c*z**2 <= e*F(".10")
        assert c*F("1.25")**2 <= F(".19")*F("2.25")*(F("2.25")-e)

    # Astar and D0 have denominator Den. K2 has denominator Den*RR.
    Den = R**2
    Astar = B*Den + A*C*R
    D0 = 2*Astar + gstar*A**2
    R2 = F(".945")*A + C
    RR = R*R2
    K2 = ((D0-Astar)*RR - F(10, 9)*gstar**2*A**2*R2 - F(".52")*C**2*Den)
    return B, Den, Astar, D0, RR, K2


def visits():
    r = x
    u = (1/(1-r0))*(r-r0)

    T=Poly(*"0.63366875596,-0.06701901233,21.04346343573,-171.47867139915,-30.51932696174,2812.87433001581,-8878.76584322592,12337.51772360246,-8280.82172045691,2190.39820018290".split(","))(u)
    Eold=Poly(*"0.01178494977,-1.22044863889,45.09048742386,-718.73264083524,5729.78173654743,-24464.11508483422,58056.48155035781,-76204.63394835115,51680.91086170300,-14123.43777463367".split(","))(u)
    Enew=Poly(*"0.00024000000,2.65226805732,-102.87703725044,1364.80045363500,-7763.10637014184,25520.98950354788,-51443.73862818220,61501.02868741251,-39568.59462009979,10495.14817958492".split(","))(u)
    check("Old price",Eold,r0)
    check("New price",Enew,r0)
    T*=F(".997384")
    Eold*=F("1.00070866")
    Enew*=F(".9986835")
    E0=Eold+Enew
    h=F(".0015")+F(".047")*u
    d0=8
    extra=(1-r)*Enew*h*(1/(2*bp**2*d0))
    check("Visit weight T", T, r0)
    check("Visit weight E0", E0, r0)
    E = r*E0
    w = (1/(2*bp**2))*(1-r)*E0
    rise = 1-(1-u)**3
    kappa = F(".087") + F(".021")*(1-(1-u)**2)
    k = r*kappa
    J = bp-k
    Q = J-kappa
    check("Positive visit Q", Q, r0, strict=True)
    check("Interference cap 1/2", F(3, 2)*Q**2 - J**2, r0)
    cap = Q**4*(1+r**2)**2 - 16*(1-r**2)*(J**2-Q**2)**2
    check("Transverse interference cap", cap, r0)
    threshold = 2*(bp-k*r) - (1+2*bp)*(1-r)*(1+F(".32")*rise)
    check("Sign threshold", threshold, r0)
    check("Second visit multiplier", bp-kappa*(1-r), r0)

    Y=bp*r-k*(1-r)
    B=Y+k+h
    check("Positive branch",F("1.5")*Y**2-B**2,r0)
    check("Positive branch, transverse",Y**4*(1+r**2)**2-16*(1-r**2)*(B**2-Y**2)**2,r0)
    check("Comparison",2*k*threshold-h*(1-r),r0)
    J0 = w.integral(r0)
    J1 = J0(1)
    tail = J1-J0
    S = ((1-r)*(T+E+2*k**2*w)).integral(r0)(1)
    assert min(S, J1) > 0
    # Pv is the numerator of P_v over Qv. Proj represents J0 P_v/16.
    Qv = r*(3-2*r) + F(".2")*(1-r)
    Pv = (1-r**2)*Qv + 2*r**3*(1-r)
    Proj = F(1, 16)*J0*Pv
    check("Positive auxiliary denominator", Qv, r0, strict=True)
    check("Auxiliary diagonal cap", Qv-Pv, r0)
    check("Auxiliary gain", Pv-2*r*(1-r), r0)
    check("Auxiliary recovery cap", F(".02")*Qv-Proj, r0)

    # U - V z + W z^2, all three numerators over Qv.
    adj = 2*(1+2*bp)*w*k*rise
    cstar = 2*bp**2 + 4*bp + F(".875")
    U0 = (r*(T+E) + w*(k+k**2*(2*r-1))).integral(r0) + F(1, 8)*tail
    V0 = (T + 2*E + 2*w*k - adj).integral(r0)
    W0 = (E + w*(k-k**2) - adj).integral(r0) + cstar*tail
    Cplus=(extra*(1+2*d0**2*(1-r))).integral(r0)
    S+=Cplus(1)
    Wgram=extra.integral(r0)
    U0+=(1+2*d0**2+d0)*Wgram-Cplus
    V0+=(1+2*d0**2+2*d0)*Wgram
    W0+=d0*Wgram
    U = Qv*U0 + Proj
    V = Qv*V0 + F("2.2")*Proj
    W = Qv*W0 + Proj
    check("Quadratic visit term without auxiliary recovery", W-Proj, r0)
    return S, J1, Qv, Proj, U, V, W


def envelope(CQ, F4):
    B, Den, Astar, D0, RR, K2 = recovery()
    S, J1, Qv, Proj, U, V, W = visits()
    H = K + S + 4*CQ/gamma
    z0, z1, z2, z3 = map(F, (".0685", ".1", ".2", ".32"))
    slope = F("2.23")
    loss = F(".19")
    # Const, Linear, Quadratic are Z M, Z N and Z RR D, respectively.
    Z = Den*Qv
    Const = Astar*Qv + (U-K*Qv)*Den
    Linear = D0*Qv + V*Den
    Quadratic = ((H-F4*z0**2)*Z + W*Den)*RR + K2*Qv
    check("Nonnegative slope", Linear, r0)
    check("Slope upper bound", slope*Z-Linear, r0)
    assert H-F4*z0**2 > loss
    check("Positive quadratic coefficient", Quadratic, r0, strict=True)
    check("Quadratic upper bound", F("17.5")*Z*RR-Quadratic, r0)
    check("Discriminant", 4*Quadratic*Const-Linear**2*RR, r0)
    steep = Quadratic - F4*(2*z1**2-z0**2)*Z*RR
    check("Derivative from .0685 to .1", 2*z0*steep-Linear*RR, r0)

    # On [.1, .2], keep both recoveries and use the weaker main estimate.
    mid = (H-F4*z1**2-loss)*Z + Astar*Qv + W*Den
    check("Envelope at .1", Const-z1*Linear+z1**2*mid, r0)
    assert 2*z1*(H-loss-2*F4*z2**2) > slope

    # On [.2, .32], use beta(r)(1-2z) and omit the auxiliary recovery.
    drop = (1-2*z2)*(Astar-B*Den)*Qv + Proj*Den
    high = Const - z2*Linear - drop + z2**2*(H-F4*z3**2)*Z
    check("Envelope at .2", high, r0)
    assert 2*z2*(H-2*F4*z3**2) > slope

    # Concavity in z^2 reduces the remaining interval to two endpoints.
    assert (H-F4*z3**2)*z3**2 > K+S
    assert H-4*CQ/gamma == K+S
    return H, S, J1


def main():
    parameters()
    print("Bernstein checks (accepted intervals or rectangles)")
    phase()
    projection()
    c1, CQ, F4 = radial()
    H, S, J1 = envelope(CQ, F4)
    expense = J1*((2*bp**2 + 1)*L - 4*bp*p + p/4)
    lower = gamma/4*(K-H*L-expense)
    upper = L + gamma*p - 4*p*Bc + 2*L*Bc**2 + c1*L - 2*lam*alpha*b*(1-p)
    assert lower - upper > F("0.00000067")
    print(f"H = {float(H):.15g}, S = {float(S):.15g}, J1 = {float(J1):.15g}")
    print(f"Lower = {float(lower):.16g}, upper = {float(upper):.16g}")
    print(f"Gap = {float(lower-upper):.15g} > 0.00000067")
    print(f"Excluded probability: {p} = {float(p):.7f}")


if __name__ == "__main__":
    main()
