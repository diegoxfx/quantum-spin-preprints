"""Two cuts of the same physical protocol. Exact arithmetic, Python 3."""
from fractions import Fraction as F
from itertools import product
if not __debug__:raise RuntimeError("Assertions required")
sign = (-1, 1)
zero = F(0), F(0)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def mul(a,x):return tuple(a*b for b in x)
def dot(x,y,k=(1,1)):return sum(a*b*c for a,b,c in zip(x,y,k))/F(2)

def run(law,cut):
    assert sum(law.values())==1 and sum(a*p for a,p in law.items())==0
    leaves={};totals={};masses={}
    for s0,s2,c,r,d,G in product(sign,sign,sign,law,sign,(False,True)):
        q=(1-r)/2
        wt=law[r]*(q if G else 1-q)/16
        u=mul((s0,s2)[cut],(c,d))
        w=mul(s0*s2,(c,d))
        a=(1+r,1-r)
        h=sub(a,(1,1))
        x=(2*s0*s2*c*r,0)
        f=((1+3*r)/(1+r),(1-r)/(1+r))
        xf=tuple(i*j for i,j in zip(w,f))
        assert q>0 and q<1 and wt>0 and min(f)>0 and sum(f)==2
        assert all(v>abs(b) for v,b in zip(a,x)) and sum(a)==2
        assert add((q,q),mul(1-q,f))==a
        assert add(mul(-q,w),mul(1-q,xf))==x
        key=s0,s2,c,r,d,G
        leaves[key]=wt,h,f,u
        for j in range(7):
            k=key[:j]
            totals[k]=add(totals.get(k,zero),mul(wt if G else 0,u))
            masses[k]=masses.get(k,F(0))+wt
    assert masses[()]==1 and totals[()]==zero
    Y={k:mul(1/masses[k],y) for k,y in totals.items()}
    mark=asym=term=tangent=invL=invR=F(0)
    for key,(wt,h,f,u) in leaves.items():
        s0,s2,c,r,d,G=key
        if G:mark+=wt
        assert Y[key]==(u if G else zero)
        left=(0,2,4) if cut==0 else (1,2,4)
        A=(F(2,3),F(1,7))
        for j in range(6):
            dy=sub(Y[key[:j+1]],Y[key[:j]])
            if j in left:
                A=add(A,dy)
                b=h if j==4 else zero
                asym+=wt*dot(dy,dy,b)
                tangent+=wt*dot(dy,dy,tuple(v*v/(1+v) for v in b))
                invL+=wt*dot(dy,dy,tuple(1/(1+v) for v in b))
            else:
                invR+=wt*dot(dy,dy)
        if not G:term+=wt*dot(A,A,sub(f,(1,1)))
    r2,r3=(sum(p*r**m for r,p in law.items()) for m in (2,3))
    assert mark==F(1,2)
    assert asym==term==(2*r2-r3)/8
    assert tangent==(r2-r3)/8
    assert invL==F(1,4) and invR==F(1,4)-r2/8
    assert asym==tangent+mark-2*mark**2+F(1,2)-invL-invR
    return len(leaves),(tangent/asym if asym else None)
if __name__=='__main__':
    n=0
    for cut in (0,1):
        for j in range(1,40):
            e=F(j,120)
            cnt,ratio=run({1-e:e, -e:1-e},cut)
            assert ratio==2*e/(1+2*e)
            n+=cnt
            n+=run({e:F(1,2),-e:F(1,2)},cut)[0]
            n+=run({-e:F(1,2),e:F(1,4),2*e:F(1,8),F(0):F(1,8)},cut)[0]
    print("OK: two cuts, 117 laws,",n,"terminals")
