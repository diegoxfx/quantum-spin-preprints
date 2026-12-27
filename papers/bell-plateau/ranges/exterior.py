"""Uniform proof for rho >= 2. Exact interpolation of all six compact boxes."""
if not __debug__: raise RuntimeError("Run without -O")
from flint import fmpq_mpoly_ctx
from math import comb
from flint import fmpq as Q,fmpq_mat,fmpz_mat
from time import monotonic
import numpy as np
import mats
from interval import row
def coeffs(f,audit=False):
    mats.setparam(f)
    c=mats.c;s=mats.s
    q=Q(1,3)+3*f/20
    assert c*c+s*s==1 and mats.p**2+mats.zeta**2<1
    w=mats.w
    ctx=fmpq_mpoly_ctx.get(('n','t','x','y','e'))
    n,t,x,y,e=ctx.gens()
    k2=(1+c)/2
    D=1+w*(1+1/c)
    r=n-t;T=n+c*t;A=T+s*x;C=T-s*x;F=A*C;J=c*n+t
    a=(k2*x+s*r/2,k2*y);b=(k2*x-s*r/2,k2*y)
    def norm(a):return a[0]**2+a[1]**2
    def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    N=(F*a[0]-r*s*(A*J+c*F)/(4*c),F*a[1]+r*s*A*s*y/(4*c))
    O=(F*b[0]+r*s*(C*J+c*F)/(4*c),F*b[1]+r*s*C*s*y/(4*c))
    def bern(poly,domains):
        deg=tuple(map(int,poly.degrees()))
        a=np.zeros(tuple(d+1 for d in deg),dtype=object);a.fill(Q(0))
        for k,v in poly.to_dict().items():a[k]=v
        for i,(d,(l,r)) in enumerate(zip(deg,domains)):
            M=np.array([[sum((Q(comb(j,k)*comb(b,k),comb(d,k))*l**(j-k)*(r-l)**k for k in range(min(j,b)+1)),Q(0)) for j in range(d+1)] for b in range(d+1)],dtype=object)
            a=np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
        return a

    tau=e
    zeta=c+(2*c+(c-1)/c)*w;p=mats.p
    L=(1-zeta)*(n+t)**2/2+(1+zeta)*(n-t)**2/2+p*(x*x+y*y)
    B1=(-s*t+c*x,y);B2=(s*t+c*x,y)
    Z=s*s*(1+s)**2/4+(1-c)**2*F/2
    C0=s*s;C1=(s*s*B1[0]+s*J,s*s*B1[1]-s*s*y)
    C2=(s*s*B2[0]-s*J,s*s*B2[1]-s*s*y)
    assert C1[1]==C2[1]==0
    C1=C1[0];C2=C2[0]
    R=s**4+2*s*s*(J*J+s*s*y*y)+Z
    def conj(a):return (a[0],-a[1])
    def add(a,b):return (a[0]+b[0],a[1]+b[1])
    def sm(a,v):return (a*v[0],a*v[1])
    H=F*L
    MM=H+tau*(tau+2*w*(F+r*T*(1-s*s/2)/c)-2*D)
    NN=add(sm(H,B1),sm(2*tau*w,N)); OO=add(sm(H,B2),sm(2*tau*w,O))
    UU=H*(1+norm(B1))+2*tau*w*F*(k2**2+r*s*s*A/(2*c)+norm(a))
    VV=H*(1+norm(B2))+2*tau*w*F*(k2**2+r*s*s*C/(2*c)+norm(b))
    WW=add(sm(H,mul(conj(B1),B2)),sm(2*tau*w*F,mul(conj(a),b)))
    def det3(m,n,o,u,v,w):
        return m*(u*v-norm(w))-v*norm(n)-u*norm(o)+2*mul(mul(n,w),conj(o))[0]
    def outer(m,n,o,u,v,w):
        return (C0**2*(u*v-norm(w))+C1**2*(m*v-norm(o))+C2**2*(m*u-norm(n))+
            2*C0*C1*(mul(o,conj(w))[0]-n[0]*v)+2*C0*C2*(mul(n,w)[0]-o[0]*u)+2*C1*C2*(mul(conj(n),o)[0]-m*w[0]))
    pp=(R*det3(MM,NN,OO,UU,VV,WW)-H*outer(MM,NN,OO,UU,VV,WW))//F
    def compact4(poly):
        ctx2=fmpq_mpoly_ctx.get(('v','z','h','tau'))
        v,z,h,tau=ctx2.gens()
        ans=ctx2.constant(0)
        order=max(i+j+k+l for (i,j,k,l,m) in poly.to_dict())
        assert order==12
        for (i,j,k,l,m),a in poly.to_dict().items():
            assert k%2==l%2==0 and (order-i-j-k-l)%2==0
            ans+=a*(1+v)**i*(1-v)**(j+k+l)*z**j*(1-z*z)**((k+l)//2)*h**(k//2)*(1-h)**(l//2)*(4*v)**((order-i-j-k-l)//2)*tau**m
        return ans
    assert pp*F==R*det3(MM,NN,OO,UU,VV,WW)-H*outer(MM,NN,OO,UU,VV,WW)
    if audit:
        from types import SimpleNamespace
        return SimpleNamespace(**locals())
    p4=compact4(pp)
    assert p4.degrees()==(12,12,3,4)
    D=mats.D
    boxes=[(-1,-c,0,D),(-c,0,0,D),(0,1,0,D/2),(0,Q(1,2),D/2,3*D/4),(0,Q(1,2),3*D/4,D),(Q(1,2),1,D/2,D)]
    scale=(1+q*q)**34
    data=[]
    for num,(a,b,t,u) in enumerate(boxes):
        r=bern(p4,[(Q(0),Q(10,179)),(Q(a),Q(b)),(Q(0),Q(1)),(Q(t),Q(u))])
        assert min(r.flat)>=0 and min(r[-1].flat)>0
        data.extend([scale*z for z in r.flat])
    return data
def main(d=76):
    start=monotonic()
    fs=[Q(j,d) for j in range(d+1)]+[Q(1,101),Q(2,103)]
    M,m=fmpq_mat([row(f,d) for f in fs[:d+1]]).inv().numer_denom()
    data=[]
    for j,f in enumerate(fs):
        data.append(coeffs(f))
        if j%5==0:print(j,monotonic()-start,flush=True)
    x,u=fmpq_mat(data[:d+1]).numer_denom()
    B=M*x
    for q,a in zip(fs[-2:],data[-2:]):
        V,d2=fmpq_mat([row(q,d)]).numer_denom()
        assert (V*B).entries()==[z*(m*u*d2) for z in a]
    shape=(6,13,13,4,5)
    results=np.array(B.entries(),dtype=object).reshape((d+1,*shape))
    print('Zeros, negative',np.sum(results==0),np.sum(results<0),flush=True)
    assert np.min(results)>=0 and np.min(results[:,:,12])>0
    assert np.count_nonzero(np.all(results==0,axis=0))==104
    assert np.count_nonzero(results==0)==8008
    print('All',results.size,'coefficients verified',monotonic()-start)
if __name__=='__main__':main()
