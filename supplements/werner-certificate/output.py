"""Independent reconstruction from occupation counts, standard library only."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json, sys
if not __debug__: raise RuntimeError("Remove -O")
raw=(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("d3.json")).read_bytes()
assert sha256(raw).hexdigest()=="8c60991127edb41274b586aff86abcf233ee40e8865256ccb97f73535b5b7a36"
doc=json.loads(raw)
s=doc["solution"]
assert len(s["alice"])==len(s["bob"])==len(s["source"])==8
assert s["q"]["pairs"]==[[i,i] for i in range(8)]
# Table II, four exact rows, as decimal strings.
rows=[(80,"1.00302570155824","0.00730175950304","1.00070669805628"),
      (17,"1.0168443940293","0.02669554060611","41.87776652675296"),
      (8,"1.03890256539105","0.05425867128999","25.73459110294401"),
      (6,"1.05","0.07","32.23128951680229")]
A=B=F(0)
for i,(m,a,b,g) in enumerate(rows):
    a,b,g=map(F,(a,b,g))
    assert a>1 and min(b,g)>0
    pairs=[(x,y) for x in range(m+1) for y in range(m+1-x)]
    N=len(pairs)
    h=F(sum(x*y for x,y in pairs),m*m)
    k=F(sum(x*(y+1) for x,y in pairs),m*m)
    assert h+k==F(sum(x*x for x,y in pairs),m*m)
    assert 9*h+3*k==N
    for flag in range(2):
        j=2*i+flag
        l,r,c=s["source"][j]
        c=F(c)
        assert (l,r,c)==(j,j,F(376,1107) if not i else F(1,4))
        for party,role in enumerate(["alice","bob"]):
            part=s[role][j]
            assert part["space"]=={"symmetric":m}
            scale=F(1107,376) if i==party==0 else F(1)
            data={key:F(value) for key,value in part["map"].items()}
            if party==flag:
                assert data=={"trace":scale*b,"reduced":scale}
                alpha,beta=data["trace"],data["reduced"]
            else:
                assert data=={"trace":scale*g*a,"reduced_transpose":-scale*g}
                gamma,delta=data["trace"],data["reduced_transpose"]
        assert -beta*delta*c*c==g*(F(376,1107) if i==0 else F(1,16))
        A+=c*c*(N*alpha*gamma+F(N,3)*(alpha*delta+beta*gamma)+beta*delta*h)
        B-=c*c*beta*delta*k
t=B/A
assert A>B>0 and t==F(doc["state"]["b"],doc["state"]["a"])
p=(3*t-1)/(3-t)
pstar=F(25,2097)
slope=(pstar+F(1,3))/(p+F(1,3))
assert 0<slope<1 and 0<pstar<p
assert slope*A/(9*A-3*B)+(1-slope)/9==F(1579,12582)
assert slope*B/(9*A-3*B)==F(543,12582)
assert F(1579-3*543,12582)==-pstar/3
print("t =",t,"p =",p,"gap =",p-pstar,"s =",slope,sep="\n")
print("PASS Table II, occupation sums, exact local channel.")
