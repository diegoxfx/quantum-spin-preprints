"""Section 17. Complementary rank-two projections and deferring local filters."""
import numpy as np

rng=np.random.default_rng(17122026)
adj=lambda A: A.conj().T
w=lambda A: np.vdot(A,A).real/2
def close(A,B):
    np.testing.assert_allclose(A,B,rtol=1.e-8,atol=1.e-8)

def mat(n,m):
    return rng.standard_normal((n,m))+1j*rng.standard_normal((n,m))

def unit(n):
    return np.linalg.qr(mat(n,n))[0]

def check_turn(A,C,a,b):
    G=adj(A)@A
    J=adj(C)@C
    g=G.diagonal().real
    j=J.diagonal().real
    k=2*a*b
    s=np.sqrt(k.prod())/(a[0]*b[1]+a[1]*b[0])
    assert k.prod()<=s*s+1.e-12 and s<=1+1.e-12
    t=(k[1]**2*g[1]*j[1]/(k[0]**2*g[0]*j[0]))**.25
    D=np.diag(np.sqrt(k*np.array([t,1/t])))
    r=(g[0]*j[1]/(g[1]*j[0]))**.25
    l=(r+1/r)/2
    x=G[0,1]/np.sqrt(g.prod())
    y=J[0,1]/np.sqrt(j.prod())
    v=abs(x+y)/2
    z=-s*(x+y)/(4*l)
    Z=np.array([[1,s*z],[s*np.conj(z),1]])
    Y=D@Z@D/(2*np.sqrt(1-abs(z)**2))
    a,b=np.diag(a),np.diag(b)
    W1=np.linalg.inv(a)@Y@np.linalg.inv(b)
    W2=np.linalg.inv(b)@Y@np.linalg.inv(a)
    for W in [W1,W2]:
        part=(W+adj(W))/2
        assert np.linalg.eigvalsh(part)[0]>0
        close(np.linalg.det(part),1)
        assert abs(np.linalg.det(W))>=1-1.e-8
    H1=A@a@W1@b@adj(C)
    H2=-A@b@W2@a@adj(C)
    close(H1,-H2)
    close(H1,A@Y@adj(C))
    Q=4*w(H1)*(1-abs(z)**2)/(k.prod()*np.sqrt(g.prod()*j.prod()))
    z2=abs(z)**2
    expanded=(1+(x*np.conj(y)).real+2*l*s*((x+y)*np.conj(z)).real
              +s*s*((2*l*l-1)*z2+(x*y*np.conj(z)**2).real))
    close(Q,expanded)
    assert Q<=1+(1-2*s*s+s**4/2)*v*v+1.e-8
    assert 4*w(H1)<=w(A)*w(C)*(1+1.e-8)
    # Adding a common positive left factor is the original unwhitened turn.
    U=unit(2)
    V=unit(2)
    c1=np.hstack((a@U,b@V))
    c2=np.hstack((b@U,-a@V))
    close(adj(c1)@c1+adj(c2)@c2,np.eye(4))

def postponed():
    K=np.eye(4)
    leftover=np.zeros((4,4),dtype=complex)
    for _ in range(3):
        U=unit(4)
        fail=U[:1]@K
        leftover+=adj(fail)@fail
        K=U[1:]@K
        K=np.vstack((K,np.zeros((1,4))))
    U=unit(4)
    effects=[adj(Y)@Y for Y in (U[:2]@K,U[2:]@K)]
    close(sum(effects)+leftover,np.eye(4))
    assert sum(np.linalg.matrix_rank(E,tol=1.e-9) for E in effects)<=4
    L=mat(2,4)
    state=mat(16,1)
    # Independent sites can execute in either order for a specified path.
    close(np.kron(U[:2],L)@np.kron(K,np.eye(4))@state,
          np.kron(U[:2]@K,np.eye(2))@np.kron(np.eye(4),L)@state)

def tests():
    n=0
    for _ in range(450):
        A=mat(rng.integers(2,5),2)
        C=mat(rng.integers(2,5),2)
        A[:,0]*=10**rng.uniform(-2,2)
        C[:,1]*=10**rng.uniform(-2,2)
        for t in [rng.uniform(0,np.pi/2,2),np.array([1.e-6,np.pi/2-1.e-6]),
                  np.full(2,np.pi/4)]:
            check_turn(A,C,np.cos(t),np.sin(t))
            n+=1
        postponed()
    print(n,"complex complementary splits and 450 postponed filters checked.")

if __name__=="__main__":
    tests()
