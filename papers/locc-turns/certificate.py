"""Exact arithmetic for the finite protocol in table.tex. Python 3.9+; standard library."""
from fractions import Fraction as Q
from pathlib import Path
import re

def require(ok, why):
    if not ok:
        raise ValueError(why)

def add(u, v):
    return tuple(a+b for a,b in zip(u,v))

def mul(c, u):
    return tuple(c*a for a in u)

def swap(u):
    return (u[1],u[0],u[3],u[2])

def bracket(u,v,p):
    a,b,r,s=add(mul(1-p,u),mul(p,v))
    require(min(a,b)>0, "inversion")
    return (1/a,1/b,r/a,s/b)

L=(Q(2),Q(0),Q(2),Q(0))
W=(Q(1,2),Q(0),Q(1),Q(0))
rows=[L,swap(L),W,swap(W)]
tex=Path(__file__).with_name("table.tex").read_text(encoding="utf8")
instructions=[tuple(map(int,t)) for t in re.findall(r"\$\((\d+),(\d+),(\d+)\)\$",tex)]
require(len(instructions)==82,"expected 82 triples")
for i,j,k in instructions:
    require(max(i,j)<len(rows) and 0<k<250,"invalid instruction")
    rows.append(bracket(rows[i],rows[j],Q(k,250)))

def branch(row,scale,y):
    a,b=rows[row][:2]
    return (scale*a*y[0],scale*b*y[1],scale,scale)

def split(parent,*children):
    rest=tuple(old-sum(p) for old,p in zip(parent,zip(*children)))
    require(min(rest)>=0 and all(min(u)>=0 for u in children),"invalid split")
    return rest

def subtree(row,x,y,reverse=False):
    """Return just the useful leaves. The remainder in every split is rejected."""
    require(x[2]==x[3]>0 and y[2]==y[3]>0,"constant end coordinates")
    require(x==branch(row,x[2],(y[0]/y[2],y[1]/y[2])),"ratios")
    if row>=4:
        i,j,k=instructions[row-4]
        a=(x[0]/x[2],x[1]/x[2])
        u=branch(i,y[2]*Q(250-k,250),a)
        v=branch(j,y[2]*Q(k,250),a)
        require(not any(split(y,u,v)),"mixture must be complete")
        yield from subtree(i,u,x,not reverse)
        yield from subtree(j,v,x,not reverse)
        return
    i=row%2
    def pairs(z,d):
        return [tuple(z[h] if h==j else z[h]/d if h==i else Q(0)
                      for h in range(4)) for j in (2,3)]
    a=pairs(x,2 if row<2 else 1)
    b=pairs(y,1 if row<2 else 2)
    if row<2:
        split(x,*a)
        for v in b:
            split(y,v)
    else:
        split(y,*b)
        for v in a:
            split(x,v)
    for u,v in zip(a,b):
        yield (v,u) if reverse else (u,v)

def confirm(row,weak):
    a,b,r,w=rows[row]
    s,f=((a+b)/2,r+w) if weak else (2/(a+b),2*(r+w)/(a+b))
    x0=(Q(1),Q(1),s,s)
    y0=(Q(1),)*4
    x=branch(row,Q(1,2) if weak else s/2,y0)
    order=(2,3,0,1) if weak else (0,1,2,3)
    orders=(order,(order[1],order[0],order[2],order[3]))
    def original(z,p):
        return tuple(z[p.index(h)] for h in range(4))
    require(not any(split(x0,*(original(x,p) for p in orders))),"root mixture")
    rewards=[]
    used=[[Q(0)]*4 for i in range(4)]
    for p in orders:
        for u,v in subtree(row,x,y0):
            u,v=original(u,p),original(v,p)
            active=[i for i in range(4) if u[i]]
            require(active==[i for i in range(4) if v[i]] and len(active)==2,"pair")
            i,j=active
            require(i<2<=j and u[i]*v[j]==u[j]*v[i]>0,"Bell condition")
            rewards.append(u[i]*v[j])
            for i in active:
                for j in active:
                    used[i][j]+=u[i]*v[j]/x0[i]
    require(all(0<=z<=1 for r in used for z in r),"joint effects")
    require(sum(rewards)==f,"reward")
    print("row",row,"useful leaves",len(rewards),"s,F",float(s),float(f))
    return s,f

def main():
    pts=[(Q(1,4),Q(1)),confirm(52,True),confirm(64,False),confirm(85,False),(Q(4,9),Q(4,3))]
    delta=Q(1727,10**6)
    ratio=Q(124,125)
    for (x,f),(y,g) in zip(pts,pts[1:]):
        require(x<y,"order")
        m=(g-f)/(y-x)
        c=f-m*x
        require(m>0 and c>0,"slope and intercept")
        r=m*c-ratio**2
        b=(m+4*delta)*(c+4*delta)-1
        require(r>Q(264,10**7) and b>Q(391,10**8),"uniform margins")
        print("margins",float(r),float(b))
    s=Q(9,25)
    (s0,f0),(s1,f1)=pts[2:4]
    d=(s-s0)/(s1-s0)
    require(0<d<1,"interpolation")
    p=((1-d)*f0+d*f1)/(4*(1+s))
    require(Q(2190030776,10**10)<p<Q(2190030778,10**10),"success at 3/5")
    x,y=Q(2,3),Q(3,4)
    require((y-x)**2/(8*(x+y))<delta and 4*x*y/(x+y)**2>ratio**2,"other intervals")
    print("p at 3/5",float(p))
    print("All exact comparisons passed.")

if __name__=="__main__":
    main()
