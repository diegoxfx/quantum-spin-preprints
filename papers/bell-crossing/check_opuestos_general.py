"""Numerical implementation checks for opposite.tex, not a proof."""
import numpy as np
from numpy.linalg import inv, det, norm
rng = np.random.default_rng(15122026)
I = np.eye(2)
O = np.zeros((2, 2))
J = np.array([[0., 1.], [-1., 0.]])
def z(n=2, m=2):
    return rng.normal(size=(n,m)) + 1j * rng.normal(size=(n,m))
def adj(a):
    return a.conj().T
def herm(a):
    return (a + adj(a))/2
def tr(a):
    return np.trace(a).real
def squared(a):
    return norm(a)**2
def positive(n=2):
    a = z(n,n)
    return adj(a) @ a / n + .2*np.eye(n)
def rt(a):
    s,u = np.linalg.eigh(a)
    return (u*np.sqrt(np.maximum(0,s)))@adj(u)
def geo(e,f):
    r = rt(e)
    return r@rt(inv(r)@f@inv(r))@r
def blocks(a,b,c):
    return np.block([[a,b],[adj(b),c]])
def pq(e,f):
    u = (e+f)/2
    p = u[:2,:2]
    q = u[2:,2:]+herm(e[2:,:2]@inv(p)@f[:2,2:])
    return p,q
def D(e,f):
    p,q=pq(e,f)
    return (det(p)*det(q)).real
def check_le(a,b,tol=2e-8):
    assert a<=b+tol*max(1,abs(a),abs(b)),(a,b)
def check_eq(a,b,tol=2e-8):
    assert norm(a-b)<=tol*max(1,norm(a),norm(b)),(a,b)
def traceless(a):
    return a-I*np.trace(a)/2

def check_derivative():
    m=z()
    m=m*rng.random()**.3/np.sqrt(2)/norm(m,2)
    a,c,b=herm(z()),herm(z()),z()/2
    B=blocks(a,b,c)
    U=blocks(I,m,I-adj(m)@m+adj(b)@b)
    V=blocks(I-m@adj(m)+b@adj(b),m,I)
    S=I-2*m@adj(m)+b@adj(b)
    T=I-2*adj(m)@m+adj(b)@b
    s,l=np.linalg.eigh(S)
    t,r=np.linalg.eigh(T)
    tau=tr(T)
    bet=adj(l)@b@r
    delta=adj(m)@b-adj(b)@m
    gamma=m@adj(b)-b@adj(m)
    d=(det(S)-det(T)).real
    check_eq(d,squared(traceless(delta))-squared(traceless(gamma)))
    check_eq(d,-np.sum((s[:,None]-t)*abs(bet)**2))
    q=np.sum(abs(bet)**2/(s[:,None]+t))
    check_le(q,1.)
    part1=tr(S@a@a)
    part2=squared(b+a@m)
    part3=squared(rt(S)@(b-a@m)@inv(rt(T)))
    part4=squared((c-adj(m)@a@m+delta)@inv(rt(T)))
    value=tr(V@B@inv(U)@B)
    check_eq(part1+part2+part3+part4,value)
    check_le(2*squared(traceless(delta))/tau,part4)
    check_le(2*(q-1)*d/tau,part2+part3-2*squared(b))
    bound=2*(q*squared(traceless(delta))+(1-q)*squared(traceless(gamma)))/tau
    check_le(bound,value-2*squared(b))
    velocity=B@inv(U)@B
    def path(eps):
        u=U+eps*velocity
        e,f=u+(1+eps)*B,u-(1+eps)*B
        return np.log(D(e,f))
    dt=1.e-6
    check_eq((path(dt)-path(-dt))/(2*dt),value-2*squared(b),3.e-6)

def check_geom():
    e,f=positive(4),positive(4)
    g=geo(e,f)
    check_eq(g@inv(e)@g,f)
    check_le(D(g,g),D(e,f))
    h,k=g[:2,:2],g[2:,2:]
    a,b=inv(rt(h)),inv(rt(k))
    l,s,r=np.linalg.svd(a@g[:2,2:]@b)
    d=(det(h)*det(k)).real**.5
    x=(d*np.sqrt((1+s[1]**2)/(1+s[0]**2)))**.5
    t=np.diag([x,d/x])
    w=blocks(a@l@t@adj(l)@a,O,b@adj(r)@t@r@b)
    check_eq(det(w),1.)
    check_eq(tr(g@w@g@w),4*np.sqrt(D(g,g)))
    # Fixed geometric mean path with a non-scalar barrier.
    R=rt(g)
    h0=inv(R)@e@inv(R)
    eig,basis=np.linalg.eigh(h0)
    log=np.log(eig)
    barrier=.1*positive(4)
    def path(t):
        vals=np.exp(log+t*np.tanh(log))
        return (R@(basis*vals)@adj(basis)@R+barrier,
                R@(basis/vals)@adj(basis)@R+barrier)
    dt=1.e-5
    em,fm=path(-dt)
    ep,fp=path(dt)
    U=(e+f)/2
    B=(e-f)/2
    check_eq((ep+fp-em-fm)/(4*dt),B@inv(U)@B)
    check_eq((ep-fp-em+fm)/(4*dt),B)
    check_eq(geo(ep-barrier,fp-barrier),g)

def check_filters():
    M=z()+I
    z0,c=1+.1*z()[0,0],1+.1*z()[0,0]
    R=z0*M@J
    N=c*inv(M.T)
    S=N@J/z0
    lb,ld=positive(),positive()
    mm,rr=M@inv(lb.T),R@inv(ld.T)
    ss,nn=S@inv(lb.T),N@inv(ld.T)
    x,y=np.hstack([mm,rr]),np.hstack([ss,-nn])
    q=abs(c/z0/det(M))**2
    check_eq(adj(y)@y,q*adj(x)@x)
    check_eq(q*abs(det(mm)*det(rr)*det(lb)*det(ld)),abs(c)**2)
    w=blocks(positive(),O,positive())
    w=w/det(w).real**.25
    cost=tr(adj(x)@x@w@adj(y)@y@w)
    check_le(8*abs(c)**2,cost*tr(adj(lb)@lb)*tr(adj(ld)@ld)/4)

def check_fresh():
    A,C=z(5,4),z(4,4)
    B=z(2,4)
    M=A[:,:2]@B[:,:2].T
    S=C[:,2:]@B[:,2:].T
    t=norm(S)/norm(M)
    P=(t*adj(M)@M+adj(S)@S/t)/2
    # Rectangular and square outcomes including singular ones.
    Q,_=np.linalg.qr(z(10,4))
    spent=0
    for o in np.split(Q,[1,3,5,7]):
        R=A[:,2:]@o[:,2:].T
        N=C[:,:2]@o[:,:2].T
        Y=(t*adj(R)@R+adj(N)@N/t)/2-herm(adj(R)@M@inv(P)@adj(S)@N)
        check_le(0,np.linalg.eigvalsh(Y)[0])
        spent+=tr(P)*tr(Y)/4
    check_eq(spent,(squared(S)*squared(A[:,2:])+squared(M)*squared(C[:,:2]))/8)

if __name__=='__main__':
    for i in range(2000):
        check_derivative()
        check_geom()
        check_filters()
        check_fresh()
    print('2000 complex cases each: derivative, geometric mean and flow, filters, arbitrary fresh instrument OK')
