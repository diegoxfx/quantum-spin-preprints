"""Rational certificate for single-copy local Bell crossing at p = 297719/1000000.

Run with Python 3.10 or later using python -B check_bound.py.
All tests use exact fractions. Only the final decimal display is rounded.
"""

from fractions import Fraction as F
from math import comb, isqrt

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
p, r0, K, bp = map(F, (".2977190", ".44", "0.924168", ".70"))
L = 1 - 2*p
b = F("0.737959998600000")
a, theta, bR, tau = map(F, ('0.084234764100000', '0.506799610600000', '0.076620518700000', '-0.004452699800000'))
b0, c0 = map(F, ('1.236103212900000', '1.262855163200000'))
Bc, xi, xi2, eta = map(F, ('0.808036202000000', '0.017008578800000', '0.002082809700000', '0.085076786000000'))
eta2, xi3, eta3 = map(F, ('0.022872976700000', '-0.006263693700000', '-0.060082196000000'))
ell1, r1 = a/(1-theta), bR/(1-tau)
gamma = (2 - b0 - ell1 + r1)/4
lam = a + bR
h1 = ell1 + r1
delta = 1 - lam/h1
d = delta + F("1e-7")
alpha = 1/(1-d)
v = lam/delta


phi = F("-0.0041913813")


def gden(t):
    return 1 - tau*t - phi*t*(1-t)


def parameters():
    assert p == F(297719, 1000000) and L > 0 and 0 < r0 < 1 and bp > 0
    assert 0 < bR <= a and 0 < theta <= F(3, 4)
    assert tau < 0 and phi < 0
    assert 0 < gamma < F(1, 2) and gamma - a/(2*theta) >= a
    assert 1 - 2*gamma - 4*bR >= ell1 + 2*bR
    assert b0 == 2 - 4*gamma - ell1 + r1
    assert 2 - 4*gamma + 4*r1 - (b0 + 2*r1) == h1
    assert lam < delta < d < 1 and lam/(1-delta) == h1
    g, h = gden(x), 1-theta*x
    rate = g-x*g.diff()
    J = 4*g + x
    check("Positive rate", rate, strict=True)
    check("Transverse perspective", rate*J - 2*x**2*g.diff().diff()*J - 4*x*rate*J.diff())
    check("Passive real price", lam*g*h - (1-delta*x)*(a*g+bR*h))
    f_aux = eta + eta2*(1-x) + eta3*(1-x)**2
    check("f >= id", f_aux)
    check("f <= 1", 1-x*f_aux)


def phase():
    s = x
    D = (c0 + 2*r1)/b0
    k = (D-1)/(2*r1)
    assert min(k, D, c0) > 0 and D == 1 + 2*k*r1
    g, h = gden(s), 1 - theta*s
    A = c0*g + 2*bR*s
    V = g + 2*k*bR*s
    C = g*h + s*(a*g + bR*h)
    price = (2-4*gamma)*g*h + s*(bR*h - a*g)
    check("Passive phase price", V*price - A*g*h)
    # For fixed s, N/J = s V_0(s) E_s(t). Lists by t powers, entries in s.
    J = [A, -(tau+phi)*A + 2*bR*V, phi*A]
    N = [D**2*g, -D**2*(tau+phi)*g - s*V,
         D**2*phi*g - s*V*(2*k*bR-tau-phi), -s*V*phi]

    def mul(p, q):
        out = [Poly(0)]*(len(p)+len(q)-1)
        for i, u in enumerate(p):
            for j, v in enumerate(q):
                out[i+j] += u*v
        return out

    def sub(p, q):
        return [(p[i] if i<len(p) else Poly(0)) - (q[i] if i<len(q) else Poly(0))
                for i in range(max(len(p), len(q)))]

    def deriv(p):
        return [i*c for i,c in enumerate(p) if i]

    W = sub(mul(N,deriv(J)), mul(deriv(N),J))
    # -(N/J)' = W/J^2; multiply the negative radial derivative by J^3.
    H = mul([Poly(0),Poly(-2)], sub(mul(deriv(W),J), mul(mul([Poly(2)],W),deriv(J))))
    sign = sub(mul([C], sub(mul(W,J), H)), mul([s*V*h],mul(J,mul(J,J))))
    width = max(map(len,sign))
    check_square("Phase curvature", [list(row)+[F(0)]*(width-len(row)) for row in sign])


def beta(t):
    coeffs = Poly(*"1,0.497382357360,0.231284496185,0.930034431104,2.023494242680,-56.110428015096,320.892451144564,-930.784593953352,1576.298467769901,-1584.799362512250,881.720852862010,-210.348796755186".split(","))
    return (1-t)*coeffs(t)


def projection():
    def data(t):
        g, h = gden(t), 1 - theta*t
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
 Poly(*'-0.00257418705341710557 0.11610589096314115390 0.00163567284525872744 -0.00126877545098310690 0.01063220097465262967 -0.00377052217295074053 0.00119769925800760759 0.00016631107020424898 -0.00005063303898330754 0.00017588872199284367 -0.00016697171634800085 0.00013048652800436757 -0.00005520079005143764 0.00001234965498529505'.split()),
 Poly(*'0.00001475424842579677 -0.00315250131851974383 0.00755253505264712105 -0.00060401644898711143 0.00099909820456680597 0.00011774784132634115 0.00012630959965870392 0.00007746047572720005 -0.00006238218214646803 0.00014523080098775976 -0.00014672002599771055 0.00011124583465182207 -0.00004728835146537101 0.00001027385299545737'.split()),
 Poly(*'-0.03305775112780329016 0.10524214366901991450 -0.06610287725757126043 0.01084394547268895331 -0.00736393225207169841 -0.00067333273754386098 -0.00048479412156506053 -0.00088661626022750923 0.00075813285635993337 -0.00124505070275003092 0.00116706173899038460 -0.00084360680104307388 0.00035130279508442350 -0.00007513810882385059'.split()),
 Poly(*'0.03409676035182063317 -0.13810109733043570421 0.10645484278479517722 0.00050918246266362511 -0.02557538012751067532 0.05163050637480543524 -0.05471592400150750647 0.05263344868083448577 -0.04203988883450614865 0.02900854383534882026 -0.01597526536282460494 0.00661308755987083976 -0.00177832907099433148 0.00024052203563407326'.split()),
 Poly(*'-0.18201559708707083093 0.35851405820402117925 0.31198676084115468767 -1.63664675139000547193 2.85388885450676843129 -3.76284661169843690948 4.05479801571108106786 -3.76093511034932343959 3.00930189413339577480 -2.02955987161246253128 1.09179745650967766723 -0.43079268469932359666 0.10877520187270736474 -0.01302444780875286444'.split()),
 Poly(*'-0.22236452952860740825 6.41802987100684713692 -31.26064076637536278660 77.30442336750548209826 -129.24293609122449655631 167.58757549174112451877 -180.42193182609745583101 167.04765734401682201499 -133.64126333617324632080 90.07916407563984468274 -48.44609763502944278081 19.10479992539889289673 -4.82127944935888012885 0.57632366409710693303'.split()),
 Poly(*'18.06398353351449990246 -227.01475957625392228019 969.64246351468692330308 -2331.87354032713919664348 3883.50670903672408024873 -5026.43006052321990502227 5407.16146690265786081586 -5003.27253440339154031117 4001.07768002942686980271 -2696.03746812843428661866 1449.67953544856280671092 -571.60413750871817163907 144.23821165452277206122 -17.24084521232375123262'.split()),
 Poly(*'-421.58202151252818844992 4994.32564138609918373718 -20992.92164245893590794809 50224.73246920472540271728 -83477.68039962224083478935 107910.56964056602779290742 -115984.20211233978208672197 107250.42203159998713934022 -85725.00502532096217538954 57742.95928239832117147299 -31040.94154384595670601943 12237.24016759416468769719 -3087.58570847403955809360 369.03320712824221588522'.split()),
 Poly(*'7030.97290475367686519531 -81277.72168268020074302177 338939.68139371954891758914 -807971.77148826867109830677 1340189.21949490278879137742 -1730095.00295839274798317643 1857699.42605102329191265263 -1716518.95197763849495144081 1371224.91103574671944617143 -923246.24697553635751065486 496163.26507607086218419555 -195562.26833856767434756562 49335.65590441609919127341 -5896.12559904094872045327'.split()),
 Poly(*'-90232.57224452610289111473 1019688.42078784933037078594 -4219267.53162880400772932704 10019661.80430787657565096650 -16582108.71703077574984484733 21373708.08320186257516799534 -22924460.47858415573509722923 21164178.81784772819714985442 -16895825.47459382143560152445 11370530.26654632964493054458 -6108594.54367695770019921374 2407140.25649785303317504350 -607168.29294098417511779207 72555.14950600499314957351'.split()),
 Poly(*'915895.22254421033449857080 -10109333.28578618014244535777 41481865.29635784018475435080 -98097326.11010880071198798396 161939691.82852792910163956216 -208379201.21182909134746920734 223218920.56998117110827618802 -205882302.19047135361379180962 164241023.79363471974327277623 -110471641.18547511114475825999 59326332.09896334010627250115 -23371966.86482321061535058716 5894224.02222669097354792523 -704260.76562087902496168240'.split()),
 Poly(*'-7491413.48873749065651681511 80687182.81892976152107954368 -328122127.61164711558822760545 772423242.01569078122981610408 -1271615002.97910237214437844194 1633216458.23720672160512147142 -1747118905.08622954454716508754 1609731668.59731869630162861716 -1283122143.72221471557586919512 862543061.17682307920370827261 -463016447.18000687028570340462 182355997.57674654530079738169 -45979801.09650835382589411435 5493082.61346524993091557373'.split()),
 Poly(*'50085186.68763052440551924754 -526027849.48572406543543925926 2118778270.30563461820435394424 -4963315205.95164835293640040839 8146571144.92885576053396576298 -10441867683.19222266802484422250 11153341433.48457167162256204626 -10264486489.71957670411575782066 8174693753.49170733417786609235 -5491665652.39199866253804318010 2946603990.94410329503621956458 -1160138042.28571535319207959541 292458647.03762656537513006208 -34934157.63587536641341315574'.split()),
 Poly(*'-276772352.37889623020371410079 2833283082.55187685400397830451 -11297739618.64440950210221556277 26326907046.80140891305041395201 -43073331631.66560180653088256038 55088077783.32579102859803460457 -58746238559.00704006379773088431 53997385307.10903530023454304571 -42963073251.12293164685650948399 28841937524.61761528726052866482 -15467766730.38260741144823818441 6087912259.94105730328155983520 -1534345607.94026142085262154449 183248510.30186912357065959861'.split()),
 Poly(*'1275216679.32010545139241645243 -12721386489.28466022816409497224 50196055567.34444704580289309580 -116323063606.92670012035800574057 189665295050.28305815161561250656 -242000426717.03633310679265609965 257622307612.65254530421492808285 -236481396900.63688320712421632982 187965160652.84010886235038507561 -126089872685.23327702673480500528 67585373533.92556637769161261273 -26591034613.16047443763056536166 6700118403.70718813227830861005 -800066312.76298919562933804707'.split()),
 Poly(*'-4931737279.19430012305153513103 47944944030.79792735051311553491 -187132792784.78935905171552602108 431132986706.99782539002711417906 -700421877480.38985638731112129970 891462958099.43870896630130667872 -947254522275.86485212696882881945 868285996356.57465233424555825439 -689400047803.37593789423989123649 462089203675.07755509769408166923 -247543734261.08298996346414439816 97356592619.66531796473547638750 -24524358585.29910340387627661696 2927941169.77402194438892856400'.split()),
 Poly(*'16088995755.42632521016707342239 -152459403044.49486886039322459732 588437918378.74672379059164823030 -1347459534926.17545734141791384032 2180766284402.70263220807897803304 -2768263924510.75671848464136396905 2935757595748.74861489552511381623 -2686965670087.46548878035094763078 2130934905159.42499045832661966593 -1427101982620.31729975420296506043 764045992072.02350380378799573385 -300367774167.29767836897926235333 75642089447.90511540984940845186 -9029100162.73298439523397908457'.split()),
 Poly(*'-44428456469.48852791418392185808 410512952931.50684344866382164932 -1566419627230.83482960816036755616 3564324517667.55378183950543603864 -5745660217491.47310512525459987698 7273374572062.25959460216822372302 -7697567883054.88168434150926197892 7034060784169.68096254895960865513 -5571682008436.37568480395537328639 3728043114990.45216635788941896132 -1994661115906.35340388951202797354 783814384235.22364766616092016392 -197330576300.51667558058675188479 23549780037.52788785990108602927'.split()),
 Poly(*'104055195620.31626434078721901219 -937958851590.11389251602308964240 3537709320454.49420668369551222061 -7997559278660.62523795705882754313 12838667646870.87299957724647376846 -16205415763278.46347627825630012672 17113572152902.47466779783266400574 -15612431776310.29566357312148916605 12350847716976.70089319692346760137 -8256224895531.20461591267352652854 4414477949799.11950911731574678433 -1733899845855.92997527147596529058 436384680932.91363610260516092918 -52067763169.25481922716265150084'.split()),
 Poly(*'-206820712397.95328990406788181795 1819816578427.04476645475701476502 -6783765318703.72656386146104728680 15233385042698.57998378085112575628 -24349807744368.83814423243413443830 30642940916156.61745515091383016938 -32287511787223.94408086466268333124 29404264038358.24616736953864981429 -23230459555538.21280260058116296984 15513651840797.85861745401661029170 -8289114332978.35705260805825561176 3254198624628.26656216931128956359 -818742880679.72235822315361006181 97667383613.35114784210910298104'.split()),
 Poly(*'348564222087.73398581874545053631 -2995881816207.02974080733884008780 11036830636175.38300994614896800428 -24614798108392.41918355382695396951 39171973877027.08229126047350157853 -49142774343684.90031903121467912094 51659599158121.26536724356579856868 -46961640289193.41725082971700688844 37050049712697.54681217199493585948 -24717181199860.83677973182245406537 13197042603397.22239050192911273685 -5178393213137.03421211624925305726 1302418259546.82298194914886563588 -155328427124.11706570674775144646'.split()),
 Poly(*'-496915429341.03743283883089771478 4174980354391.49676602378952334290 -15200038015765.95145871151283919350 33664391242963.74098169984650127396 -53331062163214.01429715823719179917 66691844893949.04032834649025502413 -69938763382562.56220009008845862476 63459920322052.07789028429859721512 -49994416714555.06967334112413164979 33317247839284.74558089570978743207 -17775363994431.11503730165196160343 6971257377535.51777411379886952837 -1752721319262.63490583271231216291 208981519479.18865342069279246640'.split()),
 Poly(*'596721472030.29056614623787354852 -4904733151646.42642124935768337898 17647816366167.15263828332525759349 -38810651849434.27659241867880936622 61199503095050.89349785640629936521 -76280267314362.30695377704653207845 79796000223859.15442418580368917043 -72264875760622.41496729366892566622 56846772176204.59662971029521206073 -37842138619421.14017613180255283813 20173707168567.97136357500458268523 -7907602324122.47590424301651727399 1987410463464.61008128955030767788 -236904589556.45745495443799286826'.split()),
 Poly(*'-599790184106.97863872782043285452 4826922354234.70472883742890825152 -17165848915347.76330019272370414973 37482662063346.22773116136672593945 -58827338235163.25856881456080990924 73077483073417.21440614669399495551 -76251678607363.36213257796265321093 68918816442926.38034792388396578027 -54132098982357.98009347412771600801 35994243449454.83633572320972927931 -19173154800133.28907881737035798413 7511247152005.70954664462643978729 -1887082524252.11543512598498153982 224886969465.08582380923932078876'.split()),
 Poly(*'500078049170.59127910705321591696 -3943666805727.46082949656378349564 13863288523599.60723798941604983477 -30055179858510.84283061703690895851 46945229443095.55288632287852434221 -58117786657764.31245412637392941006 60485116971661.11738517369706218918 -54558131351901.09836762160757027746 42785725157004.63287864671314985717 -28416646370727.50081016888054579263 15124276008072.33320519058097723105 -5921693438915.93959204800949171948 1487155382682.53375215463829741029 -177179767096.47806632228871476924'.split()),
 Poly(*'-341497088014.43485222792284121847 2641251312577.94721161962743815619 -9179408693393.33322590295206510394 19758302906673.73725847410716213407 -30713123758594.61143717907469813563 37890728985094.96904960528316752804 -39330221408541.03776384801094575655 35403230956462.56820067176138744995 -27719825021553.70649952806424129878 18388613257112.39840102038747700454 -9778758118333.60421880953611180979 3826502541452.92287191494427193616 -960594154261.34005741064611778403 114414025510.60415543739693386082'.split()),
 Poly(*'187637463102.82352887420130150560 -1424533462292.75346992499149198082 4895523497167.67389098952326352658 -10462145540188.53582707052733093745 16183911483170.15103287894503906194 -19896059957396.56442493709707433070 20596742082977.54280037377824438784 -18501473839860.64839122999825231265 14462718787055.34829787256445828691 -9582598046243.62596109987926764340 5091475317865.53960923452395792144 -1991148715775.01764958198126781776 499649538936.12888881563721144436 -59495459596.09106896212675859303'.split()),
 Poly(*'-80859264217.32568541227494675954 603089674257.05796337155440432956 -2049867282119.62660214441033545327 4349600676104.77064423761497796052 -6695668752191.73246488510964989724 8202392309770.71686050291617623852 -8468330687628.45082348719522549446 7590763111980.92338337953150917952 -5923999342027.26296405710043814009 3920260240493.49538764457940562382 -2081107944916.68535584039285888436 813376939883.53917134894524984530 -204020731542.21373185625345405739 24286749470.56854985679261205508'.split()),
 Poly(*'26298485053.53181083852552420638 -192862067556.64128867464466618781 648508690009.09432048955910990315 -1366365510064.34606380647817824444 2093118988308.19182505723529090011 -2555035717470.28092746941001627130 2630701891385.12661539126594118520 -2353046245724.50352812639530421371 1833318691796.37137026095574142723 -1211707048134.38369427506108131429 642674955801.62799181693833668464 -251027860033.41277203660243864258 62939349963.22557646272163648331 -7490178264.30944001157570698338'.split()),
 Poly(*'-6065386931.69330180913887838242 43772174374.49840902140826506214 -145650009709.31146456876837272048 304736193387.06998249104365813167 -464559261839.11844508864823024762 565066024718.60052994531561243967 -580211784302.40733468606778783407 517858041685.71284691093758257279 -402800707532.82848733462774698463 265891425695.38147011075668525475 -140898964047.53839828984848606269 55000724925.14753775618398941484 -13784286669.78790664913241710708 1639937686.22510883481080713319'.split()),
 Poly(*'883603195.96297732666323239404 -6280193839.71594258348263331196 20685036244.84343286030424619358 -42980966140.59658288009034966484 65207513882.79950406726375687280 -79034038151.71486872372493342706 80930674315.34275455457252562383 -72077479630.38656340804618832209 55968951267.75988276012276468348 -36898764461.14010940758571702240 19535372066.20783994053601452714 -7620961758.24846068239754910260 1909146761.94652182258260704284 -227067061.85528036522335622110'.split()),
 Poly(*'-61097648.45849183281413970802 428016901.60790800076796173021 -1395886716.37020382976331194091 2880902960.76100809866458616972 -4349859077.12324965328054619321 5253616049.22807760882217304474 -5365021006.36165807643759293706 4767817984.55283760545325281195 -3696011937.68584253628321461023 2433582469.90126715125714308566 -1287241243.51590810259992005437 501849581.85283950856414458712 -125665267.48809258478089197889 14941725.84022769357146668936'.split()),
]
def radial():
    assert len(Dlow) == 32 and all(len(row) == 14 for row in Dlow)
    t = x
    g = b*t + xi*t*(1-t) + xi2*t*(1-t)**2 + xi3*t*(1-t)**3
    f = t + eta*t*(1-t) + eta2*t*(1-t)**2 + eta3*t*(1-t)**3
    assert g(0) == f(0) == 0 and g(1) == b and f(1) == 1

    def radial_part(poly):
        return poly.diff() + 2*t*poly.diff().diff()

    beta_R = radial_part(g)
    W = (delta/lam)*radial_part(f)
    check("Radial W > 1", W-1, strict=True)
    s = x
    J = (1-theta*s)*(gden(s))
    P = s*(a*(gden(s)) + bR*(1-theta*s))
    T = J + P
    # Clear W(t)T(s)-J(s) > 0. Rows index powers of t, columns powers of s.
    test = [[F(0)]*17 for _ in range(35)]

    def accumulate(left, right, factor, i=0, j=0):
        for h, c in enumerate(left):
            for l, e in enumerate(right):
                test[i+h][j+l] += factor*c*e

    accumulate(W, P, Bc**2)
    accumulate(Poly(1), J, -Bc**2)
    accumulate(beta_R, J, 2*Bc)
    accumulate(beta_R**2, T, -1)
    curvature = [[F(0)]*32 for _ in range(43)]
    diagonal = [F(0)]*45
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
    c1, CQ, F4 = C[1], C(1)-C[1], 4*(C[2]+F(".00004"))/gamma
    assert C(0) == 0 and min(c1, CQ, F4) > 0
    check("Convex terminal penalty", C.diff().diff())
    check("Fourth-order estimate", F(".00004")-x*Poly(*C[3:]), 0, F(".32")**2)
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



def lowerroot(x):
    n=10**10
    return F(isqrt(x.numerator*n*n//x.denominator),n)

def capcheck():
    # u interval [a,b], S interval [s,t]. All bounds outward.
    def defect(a,b):
        r=F(".44")+F(".56")*a
        R=F(".44")+F(".56")*b
        k=lowerroot(1-R*R)
        K=lowerroot(1-r*r)+F(1,10**10)
        alpha=(1+r*r)/(4*K)
        shift=F("1.045")+F(".105")*b*(1-a)
        base=(F(".087")+F(".042")*b+F(".027")*b**2+F(".030")*b**3+F(".014")*b**6)
        km=shift*base
        kp=shift*(base+F(".22")*b**7)
        h=F(".0015")+F(".047")*b+F(".018")*b**3+F(".045")*b**6
        bp=F(".7")
        Q=bp-(1+R)*km
        Y=bp-kp*(1-r)
        if min(Q,Y)<=0:return False
        beta=1+max(km/Q,(kp+h/r)/Y)
        D=beta*beta-1-alpha
        if D<=0:return True
        if 4*D>k or D>=alpha:return False
        def split(s,t,depth):
            nonlocal cells
            J=lowerroot(1-s*s)+F(1,10**10)
            if (2-K)*(1/J-1)>=4*D:
                cells+=1
                return True
            if t<1:
                B=k+2/J-2
                C=(1-r)/(1-t)
                if B-C>=4*D and B*(alpha-D)>=C*(alpha+D):
                    cells+=1
                    return True
            m=(s+t)/2
            return depth<12 and split(s,m,depth+1) and split(m,t,depth+1)
        return split(F(0),F(1),0)
    cells=0
    def check(a,b,depth):
        nonlocal cells
        start=cells
        if defect(a,b):return 1
        cells=start
        assert depth<13,(float(a),float(b))
        m=(a+b)/2
        return check(a,m,depth+1)+check(m,b,depth+1)
    print("Cap intervals and boxes",check(F(0),F(1),0),cells)

def visits():
    r = x
    u = (1/(1-r0))*(r-r0)

    T=Poly(*"0.624061853236,-0.362517674908,40.375599708888,-430.294856204448,-315.610176349952,17177.388297408000,-85828.730134247424,212607.002384302080,-305694.323572801536,259553.669294063616,-121109.225483010048,24000.061838983168".split(","))(u)
    Eold=Poly(*"0.003930562186,-0.595858942826,31.793385778432,-744.691056652768,9031.709939048448,-62096.648502227968,257011.306136922112,-660235.217879056384,1055239.516063924224,-1016746.050406973440,539068.965516738560,-120560.091268120576".split(","))(u)
    Enew=Poly(*"0.000001000000,3.604550395936,-175.635262720680,2890.944940550048,-20005.468054624896,83061.304747163136,-240214.887177998336,501069.310635622400,-724206.871241752576,670593.555874185216,-351910.121114173440,78900.398707965952".split(","))(u)
    # Include the three overall weight factors in the visit integrals.
    T = F(".9992")*T
    Eold = F(".99815")*Eold
    Enew = F(".9952")*Enew
    check("Old price",Eold,r0)
    check("New price",Enew,r0)
    E0=Eold+Enew
    h=F(".0015")+F(".047")*u+F(".018")*u**3+F(".045")*u**6
    # D = d0 = s + d. The two tests use d=0 or d=7.3 and s=.7.
    d0=8
    s=F(".7")
    tilt=d0-s
    assert 0<s<d0 and tilt>0
    # For 0 <= z <= 1/3 the larger singular value at the minimum is 1+s+2*tilt.
    cutoff = F(1, 3)
    Llarge = 1+s+2*tilt
    assert F(".32") <= cutoff and (1-cutoff)*Llarge**2 >= (1+cutoff)*(1+s)**2
    assert cutoff == (1-cutoff)/2
    assert (Llarge**2+(1+s)**2)/2 == (1+s)**2+2*tilt*(1+d0) and d0 == 8
    extra=(1-r)*Enew*h*(1/(2*bp**2*d0))
    check("Visit weight T", T, r0)
    check("Visit weight E0", E0, r0)
    E = r*E0
    w = (1/(2*bp**2))*(1-r)*E0
    rise = 1-(1-u)**3
    kappa = F(".087") + F(".042")*u + F(".027")*u**2 + F(".030")*u**3 + F(".014")*u**6
    stretch=F("1.045")+F(".105")*u*(1-u)
    kappa = kappa*stretch
    k = r*kappa
    J = bp-k
    Q = J-kappa
    check("Positive visit Q", Q, r0, strict=True)

    capcheck()
    km=k
    kappa = kappa + F(".22")*u**7*stretch
    k = r*kappa
    Y=bp*r-k*(1-r)
    B=Y+k+h
    H=(k+km)*(1+2*bp+k-km)
    Z=km*(bp-km)*(1+r)+k*(bp+k)*(1-r)
    assert bp == F(".70") and r0 == F(".44")
    check("Positive Y",Y,r0,strict=True)
    check("Positive second visit multiplier", bp-kappa*(1-r),r0,strict=True)
    check("Comparison with S=0",2*Z-(H*(1+F(".32")*rise)+h)*(1-r),r0)
    check("Slope of comparison in S", km*(1+r)-k*(1-r),r0)
    check("Conservative tail",1+2*bp-k-km,r0)
    check("Nonnegative slope difference",k-km,r0)
    check("Positive lower slope",km,r0,strict=True)
    check("Positive kappa", kappa, r0, strict=True)
    check("Positive j", h, r0, strict=True)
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
    adj = w*(2*k*(1+2*bp)-H*(1-rise)**3)
    Diff = (w*H*((1-rise)-(1-rise)**3)).integral(r0)
    cstar = 2*bp**2 + 4*bp + F(".875")
    U0 = (r*(T+E) + w*(k+k**2*(2*r-1))).integral(r0) + F(1, 8)*tail
    V0 = (T + 2*E + 2*w*k - adj).integral(r0)
    W0 = (E + w*(k-k**2) - adj).integral(r0) + cstar*tail
    Cplus=(extra*(1+2*d0**2*(1-r))).integral(r0)
    S+=Cplus(1)
    Wgram=extra.integral(r0)
    U0+=(1+2*d0**2+d0)*Wgram-Cplus
    # Add q(z) Wgram, q(z) = z on [0,.32], on both sign branches.
    V0+=(2*d0**2+2*d0)*Wgram
    W0+=d0*Wgram
    # The actual weight w_g is extra*d0/tilt. On z <= .32 the
    # common offset s contributes s*(1+z^2) even without a visit.
    G=Wgram(1)*d0/tilt
    U0+=s*G
    W0+=s*G
    S+=(1+s**2)*G-Wgram(1)
    U = Qv*U0 + Proj
    V = Qv*V0 + F("2.2")*Proj
    W = Qv*W0 + Proj
    check("Quadratic visit term without auxiliary recovery", W-Proj, r0)
    return S, J1, Qv, Proj, U, V, W, Diff, s*G


def envelope(CQ, F4):
    B, Den, Astar, D0, RR, K2 = recovery()
    S, J1, Qv, Proj, U, V, W, Diff, offset = visits()
    limit = K
    H = limit + S + 4*CQ/gamma
    z0, z1, z2, z3 = map(F, (".0685", ".1", ".2", ".32"))
    slope = F("2.23")
    loss = F(".19")
    # Const, Linear, Quadratic are Z M, Z N and Z RR D, respectively.
    Z = Den*Qv
    Const = Astar*Qv + (U-limit*Qv)*Den
    Linear = D0*Qv + V*Den
    Quadratic = ((H-F4*z0**2)*Z + W*Den)*RR + K2*Qv
    check("Nonnegative slope", Linear, r0)
    check("Slope upper bound", slope*Z-Linear-Z*Diff, r0)
    assert H-F4*z0**2 > loss
    check("Positive quadratic coefficient", Quadratic, r0, strict=True)
    check("Quadratic upper bound", F("18.5")*Z*RR-Quadratic, r0)
    check("Discriminant", 4*Quadratic*Const-Linear**2*RR, r0)
    steep = Quadratic - F4*(2*z1**2-z0**2)*Z*RR
    check("Derivative from .0685 to .1", 2*z0*steep-Linear*RR, r0)

    # On [.1, .2], keep both recoveries and use the weaker main estimate.
    mid = (H-F4*z1**2-loss)*Z + Astar*Qv + W*Den
    check("Envelope at .1", Const-z1*Linear+z1**2*mid-z1*(1-z1)*Z*Diff, r0)
    assert 2*z1*(H-loss-2*F4*z2**2) > slope

    # On [.2, .32], use beta(r)(1-2z) and omit the auxiliary recovery.
    drop = (1-2*z2)*(Astar-B*Den)*Qv + Proj*Den
    high = Const - z2*Linear - drop + z2**2*(H-F4*z3**2)*Z
    check("Envelope at .2", high-z2*(1-z2)*Z*Diff, r0)
    assert 2*z2*(H-2*F4*z3**2) > slope

    # Concavity in z^2 reduces the remaining interval to two endpoints.
    assert (H-F4*z3**2)*z3**2 > limit+S
    assert H-4*CQ/gamma == limit+S
    return H, S, J1, limit


def main():
    parameters()
    print("Bernstein checks (accepted intervals or rectangles)")
    phase()
    projection()
    c1, CQ, F4 = radial()
    H, S, J1, limit = envelope(CQ, F4)
    expense = J1*((2*bp**2 + 1)*L - 4*bp*p + p/4)
    lower = gamma/4*(limit-H*L-expense)
    upper = L + gamma*p - 4*p*Bc + 2*L*Bc**2 + c1*L - 2*lam*alpha*b*(1-p)
    assert lower - upper > F("0.00000084")
    print(f"K = {float(limit):.15g}")
    print(f"H = {float(H):.15g}, S = {float(S):.15g}, J1 = {float(J1):.15g}")
    print(f"Lower = {float(lower):.16g}, upper = {float(upper):.16g}")
    print(f"Gap = {float(lower-upper):.15g} > 0.00000084")
    print(f"Excluded probability: {p} = {float(p):.7f}")


if __name__ == "__main__":
    main()
