from calculus import *
from functools import lru_cache

RAD=S//10**32

def predict():
    data=[TM(list(map(int,t.split()))) for t in (DIR/'predict.txt').read_text().splitlines()]
    assert len(data)==3
    return data

@lru_cache(None)
def check():
    n=8
    m=(7+z)/2
    x=predict()
    box=[u.pad(RAD)for u in x]
    assert 97*S<100*box[0].l<100*box[0].h<99*S
    assert 3*S<100*box[1].l<100*box[1].h<5*S
    assert 198*S<100*box[2].l<100*box[2].h<200*S
    F=jets(m,x)
    G=jets(m,box)
    for i in range(n):
        mid,width=Fr(2*i+1-n,n),Fr(1,n)
        J=[[v.restrict(mid,width)for v in f.g]for f in G]
        p=[[v.mid()for v in row]for row in J]
        d=det(p)
        C=tr([[frac(v/d)for v in adjcol(p,k)]for k in range(3)])
        L=mm(C,J)
        eta=max(sum((v-int(i==j)).mag() for j,v in enumerate(row)) for i,row in enumerate(L))
        step=max(v[0].mag()for v in mm(C,[[u.v]for u in F]))
        assert 5*eta<S and 1000*step<RAD
    print('Root curve enclosed within 10^-32, contraction constant below 1/5.',flush=True)
    for A in pencils(m,*box):
        for j in range(1,4):
            d=det([row[:j] for row in A[:j]])
            assert d.bounds()[0]>0
    assert all(j.g[2].bounds()[0]>0 for j in G[:2])
    slopes=[-j.g[0]/j.g[2] for j in G[:2]]
    assert slopes[0].bounds()[0]>0 and slopes[1].bounds()[1]<0
    r=slopes[1]/(slopes[1]-slopes[0])
    assert r.bounds()[0]>0 and r.bounds()[1]<S
    # Stationarity cancels the a,b derivatives in the weighted derivative of K(m).
    L=pencils(Jet(m,[one,zero,zero]),*[Jet(v)for v in box])
    dm=[-det(p).g[0]/u.g[2] for p,u in zip(L,G)]
    slope=r*dm[0]+(1-r)*dm[1]
    lo,hi=slope.bounds(64)
    print('K slope between',lo/S,'and',hi/S,flush=True)
    assert -11*S<1000*lo<=1000*hi<-S
    return m,box,r

if __name__=='__main__':check()
