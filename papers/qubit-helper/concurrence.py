"""Numerical cross-check of the qubit collaboration identity and its decoder.

The main family is generated in stationary coordinates. A nonunitary
coordinate change then makes the reference uniform. The lower bound
is computed from the receiver effects and helper measurements, and
independently compared with the two-qubit spin-flip formula.
"""
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions.")
rng=np.random.default_rng(314159)
I=np.eye(2)
sig=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
YY=np.kron(sig[1],sig[1])
def adj(a):
    return a.conj().T
def proj(w):
    return np.outer(w,w.conj())
def close(a,b,tol=4e-10):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)
def spin(v):
    return np.einsum('j,jab->ab',v,sig)
def red(rho):
    return np.trace(rho.reshape(2,2,2,2),axis1=1,axis2=3)
def psqrt(A):
    s,V=np.linalg.eigh(A)
    assert min(s)>-1e-10
    return (V*np.sqrt(s.clip(0)))@adj(V)
def concurrence(rho):
    S=psqrt(rho)
    w=np.linalg.svd(S@YY@S.conj(),compute_uv=False)
    return max(0.,w[0]-sum(w[1:]))
def determinant(A):
    return 2*np.sqrt(max(0.,np.linalg.det(A).real))
def arbitrary_unitary(m):
    return np.linalg.qr(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)))[0]

def test_saturation(c,weight):
    a=(1+c)/2
    b=(1-c)/2
    D1=np.diag([2*np.sqrt(a*b),-2*np.sqrt(a*b),4*a*b])
    w=np.array([np.sqrt(a),0,0,np.sqrt(b)])
    W=proj(w)
    axes=np.linalg.qr(rng.normal(size=(3,3)))[0]
    raw=rng.uniform(.15,1,3)
    raw/=raw.sum()
    cq=[]
    for n in axes.T:
        beta=np.zeros((4,4),complex)
        for v in (n,-n):
            m=-np.array([0.,0.,c])-D1@v/(1+c*v[2])
            beta+=np.kron(I+spin(v),I-spin(m))/8
        close(beta@w,w/2)
        cq.append(beta)
    branches=[]
    for inds in ([0,1],[2]):
        p=sum(raw[i] for i in inds)
        beta=sum(raw[i]*cq[i] for i in inds)/p
        tau=2*beta-W
        close(tau@w,np.zeros(4))
        close(red(tau)+red(W),I)
        assert min(np.linalg.eigvalsh(tau))>-1e-12
        T=np.array([[np.trace(beta@np.kron(sig[j],sig[i])).real
                     for j in range(3)] for i in range(3)])
        n=np.linalg.svd(T)[0][:,-1]
        close(n@T,np.zeros(3))
        branches.append((p*(weight*W+(1-weight)*tau),n))
    sigma=sum(x for x,n in branches)
    close(concurrence(sigma),(2*weight-1)*2*np.sqrt(a*b))
    close(4*np.linalg.det(red(sigma))-concurrence(sigma)**2,
          4*weight*(1-weight))
    L=np.kron(arbitrary_unitary(2)@np.linalg.inv(psqrt(2*red(sigma))),I)
    rho=L@sigma@adj(L)
    close(red(rho),I/2)
    psi=psqrt(rho)
    inv=np.linalg.inv(psi)
    total=np.zeros((4,4),complex)
    C=0.
    F=0.
    kraus=[]
    for sub,n in branches:
        target=L@sub@adj(L)
        effect=(inv@target@adj(inv)).T
        total+=effect
        post=psi@psqrt(effect).T
        close(post@adj(post),target)
        for g in np.linalg.eigh(spin(n))[1].T:
            R=np.kron(I,g.conj()[None,:])@post
            M=R@adj(R)
            C+=determinant(M)
            H=psqrt(2*M.T)
            F+=np.trace(H).real**2/4
            kraus.append(H)
    close(total,np.eye(4))
    close(C**2+concurrence(rho)**2,1)
    close(2*F-1,C)
    close(sum(np.trace(H)*H for H in kraus)/2,F*I)
    close(sum(H@H for H in kraus),I)
for c in (0.,.05,.35,.73,.95,.99):
    for w in (.501,.55,.69,.8,.952):
        for _ in range(8):
            test_saturation(c,w)
print('240 collaborative binary decoders and spin-flip predictions agree')

for dim in (1,2,3,4,7):
    for _ in range(50):
        psi=rng.normal(size=(4,dim))+1j*rng.normal(size=(4,dim))
        psi/=np.linalg.norm(psi)
        rho=psi@adj(psi)
        # Rank-deficient spin-flip singular values can accumulate sqrt(eps).
        bound=determinant(red(rho))**2-concurrence(rho)**2
        assert bound>=-3e-7
        for outcomes in (2,3,5):
            rows=arbitrary_unitary(outcomes)[:,:2]
            cond=[np.kron(I,g[None,:])@psi for g in rows]
            assisted=sum(determinant(t@adj(t)) for t in cond)
            assert assisted**2<=bound+4e-7
print('750 direct helper measurements satisfy the bound')
for p in (0.,.25,1/3,.5,2/3,.97,1.):
    rho=p*proj(np.array([1.,0.,0.,1.])/np.sqrt(2))+(1-p)*np.eye(4)/4
    close(concurrence(rho),max(0.,(3*p-1)/2),2e-7)
    basis=arbitrary_unitary(2)
    cond=[np.kron(I,g[None,:]) for g in basis]
    close(sum(determinant(t@rho@adj(t)) for t in cond),np.sqrt(1-p*p),2e-7)
print('Bell mixture examples verified')

# The full fidelity region is realized by purifications of Bell mixtures.
bell=np.column_stack([np.kron(I,U)@np.array([1.,0.,0.,1.])/np.sqrt(2)
                      for U in [I,*sig]])
close(adj(bell)@bell,np.eye(4))
def score(c):
    return (1+np.sqrt(max(0.,1-c*c)))/2

def test_forward(weights,c,m):
    x,y,z,w=weights
    V=bell@np.diag(np.sqrt(np.maximum(weights,0.)))
    rho=V@adj(V)
    close(red(rho),I/2)
    close(concurrence(rho),c,1e-7)
    obs=np.array([np.trace(np.kron(a.T,a)@rho).real for a in sig])
    close(np.min(abs(obs)),m,1e-10)
    axis=sig[np.argmin(abs(obs))]
    Ms=[np.kron(I,g.conj()[None,:])@V for g in np.linalg.eigh(axis)[1].T]
    ca=sum(determinant(M@adj(M)) for M in Ms)
    close(ca,np.sqrt(max(0.,1-m*m)),1e-7)
    return score(m)
for c in np.linspace(0,1,41):
    for m in np.linspace(c,(1+2*c)/3,21):
        test_forward([(1+c)/2,(1-m)/4,(1-m)/4,(m-c)/2],c,m)
    test_forward([(1+c)/2,(1-c)/2,0.,0.],c,c)
    m=c/3
    test_forward([(1-m)/2,(1+m)/4,(1+m)/4,0.],0.,m)
print('943 realizations in dimensions two, three and four verified')

# Extremal gain. A coherent receiver filter is followed by the helper PVM.
def boundary_decoder(c):
    p=(1+2*c)/3
    a=(1+c)/2
    b=(1-c)/6
    weights=[a,b,b,b]
    forward=test_forward(weights,c,p)
    psi=bell@np.diag(np.sqrt(weights))
    rows=[]
    timeout=0.
    for effect,axis in [([.5,0.,1.,.5],sig[0]),([.5,1.,0.,.5],sig[1])]:
        post=psi@np.diag(np.sqrt(effect))
        for g in np.linalg.eigh(sig[2])[1].T:
            V=np.sqrt(2)*(np.kron(I,g.conj()[None,:])@post).T
            timeout+=sum(np.linalg.svd(V,compute_uv=False))**2/4
        for g in np.linalg.eigh(axis)[1].T:
            V=np.sqrt(2)*(np.kron(I,g.conj()[None,:])@post).T
            U,s,Vh=np.linalg.svd(V,full_matrices=False)
            correction=adj(Vh)@adj(U)
            H=correction@V
            close(H,adj(H))
            rows.append(H)
    close(sum(adj(H)@H for H in rows),I)
    collab=sum(abs(np.trace(H))**2/4 for H in rows)
    close(collab,score(c))
    close(timeout,forward)
    close(sum(np.trace(H)*H for H in rows)/2,collab*I)
    return collab-forward
# Rational bisection certificate with integer signs for the unique root.
from fractions import Fraction as Q
from math import isqrt
def cubic(x):
    return ((5*x+10)*x-5)*x-1
l,r=Q(0),Q(1)
for _ in range(75):
    mid=(l+r)/2
    if cubic(mid)<0:l=mid
    else:r=mid
assert cubic(l)<0<cubic(r)
den=10**20
def lower_sqrt(q):
    return Q(isqrt(q.numerator*den**2//q.denominator),den)
gap_lo=(lower_sqrt(1-r*r)-lower_sqrt(1-((1+2*l)/3)**2)-Q(1,den))/2
gap_hi=(lower_sqrt(1-l*l)-lower_sqrt(1-((1+2*r)/3)**2)+Q(1,den))/2
assert Q('0.0605240115092335')<gap_lo<gap_hi<Q('0.0605240115092336')
cs=float((l+r)/2)
close(boundary_decoder(cs),float(gap_lo))
for c in np.linspace(0,1,101):
    assert boundary_decoder(c)<=float(gap_hi)+1e-13
print('Exact rational enclosure: 0.0605240115092335 < gain < 0.0605240115092336')

# The fixed-basis constraint in the common-instrument construction.
def test_split(c):
    s=np.sqrt(1-c*c)
    z=np.array([0.,0.,1.])
    D=np.diag([s,-s,s*s])
    J=np.diag([1.,1.,s*s])
    S=rng.normal(size=(3,3))
    S=S@S.T+np.eye(3)*.15
    S/=np.trace(J@S)
    n=rng.normal(size=3)
    n/=np.linalg.norm(n)
    a,b=np.linalg.svd(np.atleast_2d(D@n),full_matrices=True)[2][1:]
    H=np.outer(a,a)/(a@J@a)-np.outer(b,b)/(b@J@b)
    close(H@D@n,np.zeros(3))
    close(np.trace(H@J),0.)
    W=np.linalg.inv(psqrt(S))
    roots=np.linalg.eigvalsh(W@H@W)
    l,r=-1/roots[2],-1/roots[0]
    assert l<0<r
    def state(M):
        T=-D@M
        v=-c*(z+T@z)
        return (np.kron(I,I+spin(v))+
                sum(np.kron(sig[i],spin(T[:,i])) for i in range(3)))/4
    base=state(S)
    ends=[]
    for t in (l,r):
        M=S+t*H
        close(np.linalg.eigvalsh(M)[0],0.)
        rho=state(M)
        assert np.linalg.eigvalsh(rho)[0]>-1e-10
        assert np.linalg.eigvalsh(rho)[-1]<.5+1e-10
        h=np.linalg.svd(D@M)[0][:,-1]
        for axis in (n,h):
            for g in np.linalg.eigh(spin(axis))[1].T:
                A=np.kron(I,g.conj()[None,:])
                B=A@rho@adj(A)
                if axis is n:close(B,A@base@adj(A))
                else:close(B,np.trace(B)*I/2)
        ends.append(rho)
    close((r*ends[0]-l*ends[1])/(r-l),base)
for c in (0.,.15,.68,.93,.999):
    for _ in range(50):
        test_split(c)
print('250 prescribed-basis splits preserve both conditional matrices')
