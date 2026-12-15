"""Direct tests for key.tex using NumPy only.
All logs below are natural except where log2 is used explicitly.
"""
from itertools import product
import numpy as np
from numpy.linalg import norm,eigh
rng=np.random.default_rng(547)
P=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
k=np.kron
def check(x,y,atol=5e-10):
    if norm(np.array(x)-np.array(y))>atol:raise AssertionError((x,y))
def vec(n):
    a=rng.standard_normal(n)+1j*rng.standard_normal(n)
    return a/norm(a)
def gram(x):
    return x@x.conj().T
def pi(x):
    return np.outer(x,x.conj())
def cm(m,j):return k(P[j],np.eye(m))
def tr1(a,d=2):
    n=a.shape[0]//d
    return a.reshape(d,n,d,n).trace(axis1=0,axis2=2)
def tr2(a,d=2):
    n=a.shape[0]//d
    return a.reshape(d,n,d,n).trace(axis1=1,axis2=3)
def ent(a):
    e=np.linalg.eigvalsh(a)
    e=e[e>1e-14]
    return -e@np.log2(e)
def info(a,b):
    return ent((a+b)/2)-(ent(a)+ent(b))/2
def sld(a,b,t,u):
    w,v=eigh(t*a+(1-t)*b)
    r=(v.conj().T@(a-b))@v
    d=u*w[:,None]+(1-u)*w[None,:]
    y=v@np.divide(r,d,out=np.zeros_like(r),where=d>1e-13)@v.conj().T
    return np.vdot(a-b,y).real,y
def reshape(z,q,S):
    other=[a for a in range(q) if a not in S]
    return z.reshape(2,*([2]*q)).transpose([0]+[i+1 for i in list(S)+other]).reshape(2*2**len(S),-1)
def checkpair(m,close=False):
    K=[vec(2),vec(2)]
    if close:
        K[1]=K[0]+1e-4*K[1];K[1]/=norm(K[1])
    H=[vec(2*2**m),vec(2*2**m)]
    if close:H[1]=H[0]
    cp=0;mp=0;ic=0;im=0;idep=0;qstar=0;maxmu=0
    r=np.array([[np.vdot(z,p@z).real for p in P[1:]] for z in K])
    check(np.sum((r[0]-r[1])**2),4*(1-abs(np.vdot(*K))**2))
    beta=[7/8*pi(z)+np.eye(2)/16 for z in K]
    check(np.trace((beta[0]-beta[1])@(pi(K[0])*np.log2(15))),7/8*np.log2(15)*(1-abs(np.vdot(*K))**2))
    for mask in product(range(2),repeat=m):
        S=[a for a in range(m) if mask[a]]
        n=2**len(S)
        h=[gram(reshape(z,m,S)) for z in H]
        a,b=[tr1(x) for x in h]
        Delta=h[0]-k(P[0]/2,a)
        q=np.trace(k(P[0]/2,b)@Delta@Delta).real
        qstar=max(q,qstar)
        rho=[k(pi(ell),hh) for ell,hh in zip(K,h)]
        pair=sum(rho)/2
        nks=tr1(pair,4)
        depiso=np.vstack([np.sqrt(29/32)*P[0]]+[p/np.sqrt(32) for p in P[1:]])
        joint=k(depiso,np.eye(2*n))@pair@k(depiso,np.eye(2*n)).conj().T
        bdep=tr1(joint,4).reshape(2,2,n,2,2,n).trace(axis1=1,axis2=4).reshape(2*n,2*n)
        edep=joint.reshape(4,2,2*n,4,2,2*n).trace(axis1=1,axis2=4).reshape(8*n,8*n)
        idep+=(ent(bdep)-ent(edep))/2**m
        env=[]
        for j,p in enumerate(P):
            ctl=np.block([[np.eye(2*n),np.zeros((2*n,2*n))],[np.zeros((2*n,2*n)),cm(n,j)]])
            mats=[ctl@x@ctl.conj().T for x in rho]
            dd=[tr1(x) for x in mats]
            env.append(dd)
            cs=info(*dd)-info(a,b)
            assert cs>=-2e-10
            cp+=cs/2**(m+2)
            inpair=sum(mats)/2
            bk=inpair.reshape(2,2,n,2,2,n).trace(axis1=1,axis2=4).reshape(2*n,2*n)
            ee=tr1(inpair)
            ic+=(ent(bk)-ent(ee)+ent(nks)-ent(inpair))/2**(m+3)
            for i in range(2):
                z=r[i,2]
                check(dd[i],(1+z)*h[i]/2+(1-z)*cm(n,j)@h[i]@cm(n,j)/2)
            for ix in [1,2]:
                out=[[],[]]
                for x in [-1,1]:
                    proj=k(np.array([[1,x*(1 if ix==1 else -1j)]])/np.sqrt(2),np.eye(2*n))
                    for i in range(2):
                        tau=proj@mats[i]@proj.conj().T
                        out[i].append(tau)
                        d=np.trace(cm(n,j)@h[i]).real
                        for sign in [1,-1]:
                            qx=np.trace((np.eye(2*n)+sign*cm(n,j))@tau).real/2
                            check(qx,(1+sign*d)*(1+x*sign*r[i,ix-1])/4)
                c=sum(info(*t)-info(*map(tr1,t)) for t in zip(*out))
                mp+=c/2**(m+3)
                im+=sum(ent(tr1(sum(t)/2))-ent(sum(t)/2) for t in zip(*out))/2**(m+3)
        qh=0
        for ell in [1,2,3]:
            B=[tr1(cm(n,ell)@x) for x in h]
            qh+=np.trace(B[0]@B[0]@b).real/4
            _,yc=sld(a,b,.5,.5)
            wc=B[0]-(B[0]@yc+yc@B[0])/4
            mu=norm(wc)
            maxmu=max(mu,maxmu)
            assert np.trace(B[0]@B[0]@b).real<=2*n*mu+2e-10
            j=ell%3+1
            for t,u in [(.5,.5),(.53,.46),(.44,.54)]:
                gg,y=sld(a,b,t,u)
                moments=[];loss=0
                for jj in [0,j]:
                    d0,d1=env[jj]
                    gg1,_=sld(d0,d1,t,u)
                    d=gg1-gg
                    aa=t*d0+(1-t)*d1
                    yy=k(P[0],y)
                    residual=d0-d1-u*aa@yy-(1-u)*yy@aa
                    assert norm(residual)**2<=d+2e-10
                    moments.append(tr1(cm(n,ell)@residual));loss+=d
                ww=B[0]-t*(u*B[0]@y+(1-u)*y@B[0])
                check(moments[1]-r[1,2]*moments[0],(r[0,2]-r[1,2])*ww)
                assert norm(ww-wc)<=32*max(abs(t-.5),abs(u-.5))+5e-10
                assert (r[0,2]-r[1,2])**2*norm(ww)**2<=4*loss+2e-10
        check(q,qh)
    assert qstar>=1/(144*(1+np.sqrt(2))**(4*m))
    assert maxmu>=2**(-8-7*m)
    assert ic<=-cp/2+2e-10
    check(im,-mp)
    assert idep<=info(*beta)+2e-10
    assert max((r[0,:2]-r[1,:2])**2)<=2**(m+16)*(cp+mp+2e-10)
    return [cp,mp,ic,im,idep]
for m in range(1,5):
    for c in (False,True):print(m,c,np.array(checkpair(m,c)))
