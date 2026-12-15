"""Regression checks for Section 12. A sample is not a proof of the inequalities."""
import numpy as np

rng = np.random.default_rng(419154)
I = np.eye(2)
inv = np.linalg.inv
det = lambda x: abs(np.linalg.det(x))
dag = lambda x: x.conj().T
tr = lambda x: np.trace(x).real
sq = lambda x: np.linalg.norm(x)**2
gram = lambda x: dag(x) @ x
adj = lambda h: tr(h)*I-h

def mat(m=2, n=2):
    return rng.normal(size=(m,n)) + 1j*rng.normal(size=(m,n))

def unit():
    u,_,v = np.linalg.svd(mat())
    return u@v

def reg():
    return unit() @ np.diag(np.exp(rng.uniform(-1,1,2))) @ unit()

def root(h):
    a,u = np.linalg.eigh(h)
    assert min(a)>0
    return (u*np.sqrt(a)) @ dag(u)

def ge(a,b):
    assert a+2e-8*max(1.,abs(b)) >= b, (a,b)

def eq(a,b):
    np.testing.assert_allclose(a,b,rtol=3e-8,atol=3e-8)

def check(delay):
    z = np.diag(rng.uniform(0,.998,2))
    if delay%5==1:
        z[1,1]=0
    if delay%5==2:
        z=z[0,0]*I
    if delay%5==3:
        z*=0
    s=root(I-z@z)
    E=np.block([[I,z],[z,I]])
    P,J,Y,K,L,W,B0,B1 = reg(),reg(),reg(),reg(),reg(),unit(),reg(),reg()
    R=gram(reg())
    if delay%5==4:
        R=np.diag([1.,2.])
    G=gram(reg())
    _,vecs=np.linalg.eigh(R)
    u=vecs[:,-1]
    if np.linalg.norm(z@u)>1e-12:
        v=inv(s)@z@u
        v/=np.linalg.norm(v)
        frame=lambda e: np.array([[e[0],-e[1].conjugate()],
                                    [e[1],e[0].conjugate()]])
        W=frame(u)@dag(frame(v))
    Rp=z@R@z+s@dag(W)@R@W@s
    ge(det(R),det(Rp))
    gam=(det(Rp)*det(G))**.25
    b=1/det(K)
    a0=np.exp(rng.uniform(-2,2))
    t=a0/(2*gam)
    V=root(Rp)
    lam=t*inv(V)@root(V@inv(G)@V)@inv(V)
    eq(lam@Rp@lam,t*t*inv(G))
    f,g=b*a0/2,b*gam**2
    ge(2*f*g/(f+g),b*(a0+tr(Rp@lam@G@dag(lam)))/det(I+lam))
    if delay%2:
        lam=reg()
        W=unit()
    T=np.hstack((P,P@Y))
    Q=I+(Y-z)@inv(s@s)@dag(Y-z)
    U=Y+z@lam
    V=W@s@lam
    ge(det(dag(U)@adj(Q)@U+dag(V)@adj(Q)@V)**.5,det(Y)*det(I+lam))
    eq(T@inv(E)@dag(T),P@Q@dag(P))
    Einv=inv(root(E))
    eig,X=np.linalg.eigh(Einv@gram(T)@Einv)
    v=Einv@X[:,-1]
    astar=1/eig[-1]
    e=astar**.5*T@v
    ep=np.array([-e[1].conjugate(),e[0].conjugate()])
    eq(sq(e),1.)
    ge(np.linalg.eigvalsh(gram(P)-astar*det(P)**2*adj(Q))[0],0.)
    N=-P@Y@J
    cost=sq(N-P@z@lam@J)+sq(P@W@s@lam@J)
    ge(cost,2*astar*det(P)**2*det(J)*det(Y)*det(I+lam))
    # Construct all four final pairs, with nonunitary return filters.
    c0=reg()
    c1=P@inv(K)@inv(B1.T)
    d0=(inv(c0)@N).T
    d1=(L@J).T
    lb,lc,ld=reg(),reg(),reg()
    a=np.exp(rng.uniform(-1,1))
    left=a**.5*unit()@lc@T
    a_left=left[:,:2]@inv(K)@inv(B0.T)
    a_right=left[:,2:]@inv(L)
    M=a_left@(lb@B0).T
    Nt=lc@c0@(ld@d0).T
    S=lc@c1@(lb@B1).T
    Rt=a_right@(ld@d1).T
    eq(Rt,-M@inv(S)@Nt)
    eq(gram(M),a*gram(S))
    h=det(M)*det(Nt)/2
    eq(2*h,a*b*det(P)**2*det(Y)*det(J)*det(lc)**2*det(lb)*det(ld))
    val=sq(left@v)*sq(lc@ep)*sq(lb)*sq(ld)/4
    ge(val,a/astar*det(lc)**2*det(lb)*det(ld))
    ge(4*b*cost*val/det(I+lam),16*h)
    # A complete instrument at C followed by different D instruments.
    def split(n,k):
        q,_=np.linalg.qr(mat(k*n,n))
        return np.split(q,k)
    def test(c,d):
        p=c[:,2:]@B1.T@K
        j=inv(L)@d[:,2:].T
        n=c[:,:2]@d[:,:2].T
        return sq(n-p@z@lam@j)+sq(p@W@s@lam@j)
    c=root(np.block([[gram(reg()),np.zeros((2,2))],[np.zeros((2,2)),gram(reg())]]))
    d=mat(4,4)
    lhs=0.
    for first in split(4,3):
        for second in split(4,3):
            lhs+=test(first@c,second@d)
    eq(lhs,test(c,d))
    p=c[:,2:]@B1.T@K
    j=inv(L)@d[:,2:].T
    eq(lhs,sq(c[:,:2]@d[:,:2].T)+sq(p@z@lam@j)+sq(p@W@s@lam@j))

if __name__=="__main__":
    for index in range(1200):
        check(index)
    print("Delayed intervention. 1200 complex instances, 10800 conditional pairs. OK.")
