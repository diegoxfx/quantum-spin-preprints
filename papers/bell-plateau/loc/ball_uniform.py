"""Rational proof of the ball estimates for all 1/4 <= q <= 1/3."""
if not __debug__: raise RuntimeError("Run without -O")
import localpoly as a
from fractions import Fraction as Q
from flint import fmpq as Rat,fmpq_mat
from interval import row
from time import monotonic
def params(f):
    q=Q(1,4)+f/12
    c=(1-q*q)/(1+q*q);s=2*q/(1+q*q)
    beta=Q(119,1500)*(1-f)+Q(3,20)*f-Q(2,125)*f*(1-f)
    p=Q(83,1000)+Q(19,100)*f
    return q,c,s,beta,p
def matrix(d):return fmpq_mat([row(Rat(i,d),d) for i in range(d+1)]).inv()
def checks():
    rows=[]
    for i in range(11):
        q,c,s,b,p=params(Q(i,10))
        w=c*b;eta=(2*c*c+c-1)*b;D=1+w+b
        rows.append([(1+q*q)**4*x for x in (1-p*p-(c+eta)**2, Q('.53')*s*s-eta,Q('.163')-eta,w-Q('.07'),Q('.12')-w,Q('1.27')-D,Q('.381')-2*b*D)])
    controls=matrix(10)*fmpq_mat([[Rat(x.numerator,x.denominator) for x in row0] for row0 in rows])
    assert min(controls.entries())>=0
    assert all(controls[j,k]>0 for j in range(11) for k in range(3))
    z=Q(1,32);n=1+z*z/2;s=Q('.6');c=Q(15,17);w=Q('.12')
    assert n+c*z<Q('1.029') and n+z<Q('1.032')
    assert 1-2*c*z>Q('.944') and (n+c*z)**2<Q('1.057')
    assert Q('.163')*z<Q('.006')
    assert n*n+z*z+2*c*n*z<Q('1.058')
    assert n**3-1+2*c*n*n*z+n*z*z<2*z
    assert 4-Q('1.058')-(4+Q('.163'))*Q('.53')>0
    assert Q('.07')*Q('.944')*Q('.9')**2/2>Q('.026')
    assert z*z+Q('.2')*z*(n+z)<Q('.0075')
    assert Q('.01')*((n+z)**2-1)/Q('.8')<Q('.00082')
    assert w*s*(Q('1.029')*(Q('.0075')+Q('.00082'))+s*s*z*z*(n+z))<Q('.00065')
    assert Q('.9')*Q('.944')>s*s*Q('1.00082')/2
    assert 2*w*Q('1.057')*Q(16,17)*z<Q('.00747')
    assert (1+Q('.1')*(n+z-1))*Q('.09')/Q('.8')<Q('.113')
    assert Q('.00065')+2*w*Q('.113')*s*z*z<Q('.00067')
    assert Q('.00747')+2*w*Q('.113')*Q('1.029')*z<Q('.00835')
    assert Q('.00067')**2+Q('.00835')**2<Q('.0084')**2
    assert Q('1.006')+Q('.0084')**2/4/Q('.026')<Q('1.007')
    # Delta=(1+2s-3s*s)/4 decreases over [8/17,3/5].
    Delta=(1+2*s-3*s*s)/4
    assert Q('.64')*(Delta/2-2*s*s*z*z)/(2*(Q('1.057')+Delta/2))>Q('.037')
    assert s*s*Q('.64')*(Q('1.029')**2+s*s*z*z)/4<Q('.248')**2 # c*s increasing in s here
    assert Q('.0084')/Q('.994')<Q('.0085') and Q('.026')/Q('1.006')>Q('.0258')
    v=Q(100)
    while v>Q(1,3):
        v=Q('.071')/(Q('.0258')+max(Q('.037'),Q('.32')-Q('.248')*v))
        print('R <=',float(v))
        assert v<Q(2)
    assert (1-z/3-s*s/36)**2>Q('.959')
    assert Q('.994')**2*Q('.959')/(2*Q('1.27'))>Q('.373')
    assert Q(119,1500)/4*(Q('.9')+Q('.1')*(1-z)**2)>Q('.0196')
    assert 2*Q('1.007')/(Q('.373')+Q('.0196'))<Q(26,5)
    print('Ball estimates verified.')
def scalar(f):
    q,c,s,b,p=params(f)
    a.c=c;a.s=s;a.k=(1+c)/2;a.l=(1-c)/2
    d=a.extract(a.formula(w=c*b,p=p,gamma=Q(26,5)/s**2,dt=1+Q(3,10)*f,mx=-Q(5,4)+Q(1,5)*f,my=2+Q(1,5)*f))
    scale=q*q*(1+q*q)**10
    return {k:val*scale for k,val in d.items()}
def main(d=32):
    checks();t=monotonic()
    rows=[]
    for j in range(d+1):
        rows.append(scalar(Q(j,d)))
        if j%5==0:print('Sample',j,monotonic()-t,flush=True)
    keys=sorted(set().union(*(x.keys() for x in rows)))
    Y=fmpq_mat([[Rat(x.numerator,x.denominator) for k in keys for x in [row0.get(k,0)]] for row0 in rows])
    A=matrix(d)*Y
    for j in [Rat(1,101),Rat(2,103)]:
        extra=scalar(Q(int(j.numerator),int(j.denominator)))
        V=fmpq_mat([row(j,d)])*A
        assert set(extra)<=set(keys)
        assert V.entries()==[Rat(x.numerator,x.denominator) for k in keys for x in [extra.get(k,0)]]
    margins=[]
    for values in A.tolist():
        poly={k:Q(int(v.numerator),int(v.denominator)) for k,v in zip(keys,values) if v}
        bounds=a.simplebounds(poly)
        margins.append(min(bounds))
    print('Terms',len(keys),'worst',float(min(margins)),monotonic()-t)
    assert min(margins)>Q(1,1000)
if __name__=='__main__':main()
