"""Finite checks of the comparison identities. The proofs cover arbitrary references."""
import math
import numpy as np
from scipy.special import roots_jacobi, eval_jacobi

if not __debug__:
    raise RuntimeError("Run without -O.")
rng = np.random.default_rng(314159)
dag = lambda x: x.conj().T


def isometry(n, k):
    return np.linalg.qr(rng.normal(size=(n,k))+1j*rng.normal(size=(n,k)))[0]


def density(n):
    a = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    a = a@dag(a) + 0.3*np.eye(n)
    return a/np.trace(a)


def quadratic(T, V, u):
    ev, Z = np.linalg.eigh(T)
    assert ev.min() > 1e-9
    return (np.abs(dag(Z)@V@Z)**2/(u*ev[:,None]+(1-u)*ev[None,:])).sum()


def pairs():
    for d in [2, 3, 5]:
        for _ in range(6):
            rho, sig = density(d), density(d)
            p,U = np.linalg.eigh(rho)
            q,V = np.linalg.eigh(sig)
            p,q = p[:,None],q[None,:]
            W = abs(dag(U)@V)**2
            for t in (.02,.25,.5,.83,.99):
                T = np.kron(np.diag([t,0]),rho)+np.kron(np.diag([0,1-t]),sig)
                H = np.kron(np.array([[0,1],[1,0]]),rho-sig)
                At = (W*p*q/(t*p+(1-t)*q)).sum()
                assert np.isclose(quadratic(T,H,.5),4*(1-At)/(t*(1-t)),
                                  rtol=5e-10,atol=1e-10)
                # Weighted minimum at fixed trace.
                weights = (1-t)/p+t/q
                trace_target = .41
                coeff = trace_target*(dag(U)@V)/(weights*At)
                X = U@coeff@dag(V)
                assert abs(X.trace()-trace_target) < 5e-12
                m1 = (dag(X)@np.linalg.solve(rho,X)).trace()
                m2 = (X@np.linalg.solve(sig,dag(X))).trace()
                assert abs((1-t)*m1+t*m2-trace_target**2/At) < 1e-10


def derivative():
    for d in [1,2,3]:
        for _ in range(7):
            W = isometry(2*d,d)
            Z = isometry(2*d,d)
            while np.linalg.norm(dag(W)@Z,2) > .95:
                Z = isometry(2*d,d)
            A,B = density(d),density(d)
            rho, sig = W@A@dag(W), Z@B@dag(Z)
            U = dag(W)@Z
            k0 = np.trace(A@np.linalg.inv(np.eye(d)-U@dag(U))).real
            k1 = np.trace(B@np.linalg.inv(np.eye(d)-dag(U)@U)).real
            t = .44
            b,c = 1-t,-t
            T = t*rho+(1-t)*sig
            V = t*b*rho+(1-t)*c*sig
            lam,L = np.linalg.eigh(T)
            x,y = lam[:,None],lam[None,:]
            deriv = -(np.abs(dag(L)@V@L)**2*(x-y)/y**2).sum()
            prediction = -(b-c)**2*(t*(k0-1)+(1-t)*(k1-1))
            assert abs(deriv-prediction) < 1e-8
            assert np.isclose(quadratic(T,V,0), t*b*b+(1-t)*c*c)


def qutrit():
    a = np.array([1.,-2.])
    c = 1/np.sqrt(1+a*a)
    def off(w):
        X = np.zeros((3,3),complex)
        X[-1,:2],X[:2,-1] = w,w.conj()
        return X
    F,G,K,L = [off(v) for v in (c,-1j*a*c,-1j*c,-a*c)]
    H = [off(np.zeros(2)),off(np.array([a[1]*c[1],-a[0]*c[0]])),
         off(1j*np.array([c[1],-c[0]]))]
    B = np.diag([.45,.45,.1])
    states = [np.diag([1,0,0]),np.diag([0,1,0])]
    states.extend(B+1e-3*X/(np.linalg.norm(X) or 1.) for X in H)
    v = np.sqrt(2)*np.array([[1,0],[-.5,np.sqrt(.75)],[-.5,-np.sqrt(.75)]])
    b = 1-1e-14
    for R in states:
        assert np.linalg.eigvalsh(R).min() >= 0
        assert abs(np.trace(R@K))+abs(np.trace(R@L)) < 1e-14
        mu = np.array([np.trace(R@F),np.trace(R@G)]).real
        p = (1+v@mu/b)/3
        assert p.min()>0 and np.allclose(b*p@v,mu)
        assert np.linalg.norm(mu)<.002
    assert np.linalg.norm(np.stack([X.reshape(-1) for X in (F,G,K,L)]))>0
    assert np.linalg.matrix_rank(np.stack([R.reshape(-1) for R in states])) == 5
    assert 3*1e-14 < 1e-12


def locality():
    for n in [2,4,6,10,50,100,446]:
        a = roots_jacobi(n,1,1)[0][n//2]
        assert 0<a<math.pi/(2*math.sqrt((n+1)*(n+2)))
        z,w = roots_jacobi(n+2,1,1)
        y = eval_jacobi(n,1,1,z)
        p2 = (y/(z*z-a*a))**2
        assert abs(w@(p2*z*z)/(w@p2)-a*a)<1e-10
        # Fourth-moment formula used in the companion Pauli paper.
        assert abs(w@(y*y)/(w@p2)-2*a*a*(1-a*a)/(2*n+3))<1e-10


def key():
    def h(x):
        return -sum(y*math.log2(y) for y in (x,1-x) if y)
    for q in [.50,.55,.75,.98,1.]:
        for gamma in [0.,.15,.4,.72,1.]:
            w = min(1-gamma,(2*q-1)/q)
            p=q*(1-w); d=1-q
            attained = (p+d)*(1-h(p/(p+d))) if p+d else 0.
            expected = ((q*gamma+d)*(1-h(q*gamma/(q*gamma+d)))
                        if q*gamma>d else 0.)
            assert abs(attained-expected)<1e-12


if __name__=='__main__':
    for f in [pairs,derivative,qutrit,locality,key]:
        f()
        print(f.__name__, 'PASS')
