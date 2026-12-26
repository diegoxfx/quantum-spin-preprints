"""Independent finite checks for the location detector in Section 9."""
import itertools
import numpy as np

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')

sqrt=np.sqrt

def close(a,b):
    np.testing.assert_allclose(a,b,atol=6e-12,rtol=6e-12)

def formula(d,q,v):
    A,B=q,d*(1-q)
    local=(A*((d-1)**2+1)+B+2*(d-1)*sqrt(A*A+A*B*v*v))/d**2
    sep=1-(d-1)/d**2*(B*(1-v*v)+max(0,v*sqrt(B)-sqrt(A))**2)
    return np.array([local,sep])

def verify_maps(d,q,v):
    E=np.eye(d+1)
    J=E[:,1:]
    w=E[:,0]
    r=1-q
    # Kraus branches of the dephasing channel, before decoding.
    direct=np.kron(w[:,None],J)
    helper=np.kron(J,w[:,None])
    channels=[sqrt(q)*direct+v*sqrt(r)*helper,sqrt(r*(1-v*v))*helper]
    close(sum(x.T@x for x in channels),np.eye(d))
    def apply(decoders):
        W=0.
        F=0.
        for M in decoders:
            for V in channels:
                B=M@V
                F+=abs(np.trace(B))**2/d**2
                W+=B.T@B
        close(W,np.eye(d))
        return F
    def one_way():
        for ss in itertools.product((-1,1),repeat=d):
            row=np.array([1,*ss])/sqrt(2**d)
            z=np.array(ss)/sqrt(d)
            z0=J@z
            t=sqrt(q)*z0+v*sqrt(d*r)*w
            u=v*sqrt(d*r)*z0-sqrt(q)*w
            if q==0 and v==0:
                t,u=z0,w
            t=t/np.linalg.norm(t)
            u=u/np.linalg.norm(u)
            K=J.T-np.outer(z,z0)+np.outer(z,t)
            L=np.outer(z,u)
            close(K.T@K+L.T@L,E)
            yield np.kron(row,K)
            yield np.kron(row,L)
    def sep():
        f=min(1/d,v*v*r/q) if q else 1/d
        g=1-(d-1)*f
        yield np.kron(w,J.T*sqrt(g))
        for j in range(d):
            for sign in [1,-1]:
                row=(w+sign*sqrt(d)*J[:,j])/sqrt(2)
                # Already corrected. Completion on unused directions
                # of the full input space vanishes on the code.
                K=J.T*sqrt(f)
                K[j,:]=sign*w/sqrt(d)
                yield np.kron(row,K)
    close([apply(one_way()),apply(sep())],formula(d,q,v))

def readable(d,q,t):
    A,B=q,d*(1-q)
    lam=B/(A+B)
    x=max(t,(1+lam*t)/2)
    R=sqrt(1-(lam*t)**2) if t<=1/(2-lam) else (
       t*sqrt(1-lam)+sqrt((1-t)*(1-t+lam*t)))
    lo=(A*((d-1)**2+1)+B+2*(d-1)*sqrt(A*(A+B))*R)/d**2
    if B>A and t<=(B-A)/(B+A):
        z=(1+t)/2
        L=A+B-2*sqrt(A*B*(1-t*t))
    elif B>A and t<=1-A/B:
        z=1-A*t/(B-A)
        L=(B-A)*t
    else:
        z=t
        L=max(0,sqrt(B)-sqrt(A*(1-t)))**2
    return x,z,np.array([lo,1-(d-1)*L/d**2])

def from_record(d,q,alpha,gamma):
    # Recompute the two optima by conditioning on each realized outcome.
    prob=q*alpha+(1-q)*gamma
    c=np.divide(q*alpha,prob,out=np.zeros_like(prob),where=prob>0)
    c=c.clip(0,1)
    lo=(sqrt(c+d*(1-c))+(d-1)*sqrt(c))**2/d**2
    sep=np.where(c>=d/(d+1),1.,
                 (d+(d-1)*((d-1)*c+2*sqrt(d*c*(1-c))))/d**2)
    return np.array([(prob*lo).sum(axis=-1),(prob*sep).sum(axis=-1)])

rng=np.random.default_rng(619010)
for d in (2,3,4,6):
    for q in (0,.17,d/(d+1),.95,1.):
        for v in (0,.2,.7,1.):
            verify_maps(d,q,v)
    for q in (.02,.2,.5,.65,d/(d+1),.9,.99):
        A,B=q,d*(1-q)
        for t in [*np.linspace(0,1,33),1/(2-B/(A+B)),
                  abs(A-B)/(A+B),1-min(A/B,B/A)]:
            x,z,ans=readable(d,q,t)
            grid=np.r_[x,z,np.linspace(t,1,401)]
            alpha=np.column_stack((grid,1-grid)).clip(0,1)
            gamma=np.column_stack((grid-t,1-grid+t)).clip(0,1)
            got=from_record(d,q,alpha,gamma)
            close([got[0,0],got[1,1]],ans)
            close(np.max(got,axis=1),ans)
            assert np.all(ans>=formula(d,q,sqrt(max(0,1-t*t)))-2e-12)
        for _ in range(60):
            alpha,gamma=rng.dirichlet(np.ones(8),size=2)
            t=abs(alpha-gamma).sum()/2
            assert np.all(from_record(d,q,alpha,gamma)<=readable(d,q,t)[2]+2e-12)
    print('d',d,'dephasing instruments, detector laws and critical points verified')
unread=formula(2,2/3,sqrt(.75))
read=readable(2,2/3,.5)[2]
assert np.all(abs(np.r_[unread,read]-[.94095855,.95833333,.95643546,.98570226])<5e-9)
print('discarded',unread,'readable',read)
