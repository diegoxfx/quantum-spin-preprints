"""Exact certificate. Python 3.10+, no dependencies. Do not use -O."""
if not __debug__:
    raise RuntimeError("This certificate requires enabled assertions.")
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
import json

dims=(3,3,3,4)
indices=list(product(*(range(n) for n in dims)))
def charge(t):
    a,b,c,d=t
    return ((a==1)-(b==1),(c==2)-(b==2),(a==2)-(d==3),(c==1)-(d==1))
pairs=[(i,j) for i in indices for j in indices if i<=j and charge(i)==charge(j)]
assert len(pairs)==243
def flip(v):
    a,b,c,d=v
    return (0,2,1)[c],(0,2,1)[b],(0,2,1)[a],(d+2)%4
def mirror(i,j):
    return tuple(sorted([flip(i),flip(j)]))
assert {mirror(i,j) for i,j in pairs}==set(pairs)
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]
def add(x,y):
    return x[0]+y[0],x[1]+y[1]
def mul(r,x):
    return r*x[0],r*x[1]
def mat(L,R,p,q,i,j):
    return sum(L[x][i]*R[y][j] for x,y in zip(p,q))
def success(arr):
    assert len(arr)==9 and all(type(k)==int for k in arr)
    a,b,P,S,Q,T,u,v,w=[F(k,512) for k in arr]
    assert min(Q,T,u,v,w)>0
    p,q=(1/Q,P/Q),(0,Q)
    s,t=(1/T,S/T),(0,T)
    alpha=Q**2*a
    beta=T**2*b
    e=add(p,mul(-beta,q))
    r=add(t,mul(beta,s))
    A=[p,q,mul(u,add(q,mul(alpha,p)))]
    B=[s,t,mul(v,r)]
    C=[e,mul(1/(v*w),add(q,mul(-alpha,e))),mul(1/v,q)]
    D=[add(s,mul(alpha,r)),mul(v*w,r),add(mul(-1,s),mul(alpha,t)),mul(-1/u,t)]
    for i,j in product(range(2),repeat=2):
        M=mat(A,B,(0,1),(0,1),i,j)
        N=mat(C,D,(0,1),(0,1),i,j)
        S0=mat(C,B,(0,2),(0,2),i,j)
        R=mat(A,D,(0,2),(2,3),i,j)
        assert M==N==S0==-R
    assert p[0]*q[1]-p[1]*q[0]==s[0]*t[1]-s[1]*t[0]==1
    return A,B,C,D
def component(v,i):
    a,b=1,0
    for x,j in zip(v,i):
        c,d=x[j]
        a,b=a*c-b*d,a*d+b*c
    return a,b

data=json.loads(Path(__file__).with_name("sepmulti.json").read_text(encoding="utf-8"))
den=data["den"]
scale=data["scale"]
assert den==2**20 and scale==10**15
assert len(data["pro"])==122
assert [row for row,weight in data["succ"]]==[
    [269,-227,-117,119,517,515,512,511,528],
    [269,-227,-117,120,516,516,512,512,544],
    [270,-228,-118,120,489,545,445,554,579]]
total={p:0 for p in pairs}
mass=0
for arr,num in data['succ']:
    assert type(num)==int and num>0
    G=success(arr)
    mass+=num
    for i,j in pairs:
        total[i,j]+=num*prod(dot(L[a],L[b]) for L,a,b in zip(G,i,j))
discards={p:0 for p in pairs}
for rows,num in data['pro']:
    assert type(num)==int and num>0
    assert tuple(map(len,rows))==dims
    assert all(len(z)==2 and all(type(k)==int for k in z) for row in rows for z in row)
    amplitudes={i:component(rows,i) for i in indices}
    for i,j in pairs:
        discards[i,j]+=num*dot(amplitudes[i],amplitudes[j])
for p in pairs:
    total[p]=(total[p]+F(discards[p],den**8))/scale
err={(i,j):(total[i,j]+total[mirror(i,j)])/2-(i==j) for i,j in pairs}
cost=16*sum(abs(z)*(1+(i!=j)) for (i,j),z in err.items())
p=F(mass,2*scale)
print("terms",len(data['succ']),len(data['pro']),"unscaled",p)
print("cost x 10^12, upper bound",1+cost*10**12//1)
assert cost<F(1120184,10**12)<F(3,2*10**6)
assert p==F(102490599870983,400000000000000)
assert p/(1+F(3,2*10**6))==F(102490599870983,400000600000000)
assert p/(1+F(3,2*10**6))>F(256226,10**6)
print("OK")
