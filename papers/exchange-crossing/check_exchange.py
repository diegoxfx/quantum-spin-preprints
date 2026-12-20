"""Independent finite examples for Two half-dimension laws.
Python 3.10+, NumPy. No data files or network access. Run without -O.
"""
from fractions import Fraction as F
from itertools import product
from math import pi, sqrt, acos, asin, cos, sin, log2
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
rng = np.random.default_rng(20261220)
tol = 2e-9


def swap(n):
    return np.eye(n*n).reshape((n,)*4).transpose(1,0,2,3).reshape(n*n,n*n)


def adj(x):
    return x.T.conj()


def rand(d, k=None):
    if k is None:
        k = d
    return rng.normal(size=(d,k))+1j*rng.normal(size=(d,k))


def omega(h):
    ev = np.linalg.eigvalsh(h)
    return max(abs(np.clip(ev,-z,z).mean()) for z in abs(ev))


def central():
    ntests = 0
    for n in range(2,6):
        d = n*n
        W = swap(n)
        for t in range(28):
            V = sum(np.kron(rand(n),rand(n)) for _ in range(t%6+1))
            V /= np.linalg.norm(V)/n
            A = W@V
            H = (A+adj(A))/2
            ev = np.linalg.eigvalsh(H)
            dev = omega(H)
            for k in range(d//2+1):
                assert abs(ev[k:d-k].sum()) <= d*dev+tol
            k = rng.integers(1,d+1)
            s = min(k,d-k)
            Q = np.linalg.qr(rand(d,k))[0]
            score = np.trace(adj(Q)@A@Q).real
            bound = sum(np.linalg.svd(A@Q,compute_uv=False)[:s])+dev*d
            assert score <= bound+tol
            U = rand(d,s)@rand(s,d) if s else np.zeros_like(A)
            X = U + V
            c = np.trace(W@X)/d
            phase = np.conj(c)/abs(c) if abs(c)>0 else 1
            h2 = (phase*A+adj(phase*A))/2
            assert abs(c) <= sqrt(2*s/d)*np.linalg.norm(X)/n+omega(h2)+tol
            ntests += 1
    return ntests


def codes():
    count = 0
    for n in range(3,10):
        W = swap(n)
        I = np.eye(n)
        for h in range(2,n):
            Q = np.diag([1.]*h+[0.]*(n-h))
            parts = [np.kron(a,b) for a,b in product([Q,I-Q],repeat=2)]
            P = np.eye(n*n)-parts[0]@(np.eye(n*n)-W)/2
            d = n*n-h*(h-1)//2
            assert abs(P.trace()-d)<tol and np.allclose(P@P,P)
            gamma = h*(h+1)/(2*d)
            for u,p in [(1.,1/3),(.8,.8),(.5,.4),(.1,.03)]:
                a = min(u,p/gamma)
                b = (p-gamma*a)/(1-gamma)
                ops = [sqrt(a)*parts[0]]+[sqrt(max(0,b))*M for M in parts[1:]]
                E = P@sum(adj(K)@K for K in ops)@P
                assert abs(E.trace()/d-p)<tol
                assert np.linalg.eigvalsh(E)[-1]<=u+tol
                if p == u:
                    assert np.allclose(E,p*P)
                mass = sum(abs(np.trace(P@W@K)/d)**2 for K in ops)
                assert mass >= a*gamma**2-tol
                assert abs(mass-a*gamma**2-b*((n-h)/d)**2)<tol
                count += 1
    return count


def geometry():
    count = 0
    for _ in range(2048):
        u,v = rng.random(2)
        alpha,beta = acos(u),asin(v)
        if alpha <= beta:
            continue
        t = (alpha+beta)/2
        s,c = sin(t),cos(t)
        x = c-s*cos(alpha)/sin(alpha)
        y = s-c*sin(beta)/cos(beta)
        assert min(x,y) >= -tol
        a = sqrt((c-x)**2+s*s)+x*u
        b = sqrt((s-y)**2+c*c)+y*v
        assert max(abs(a-b),abs(a-cos((alpha-beta)/2)))<tol
        count += 1
    for n in [2,3,4,5]:
        W = swap(n)
        V = np.kron(rand(n),rand(n))
        V *= n/np.linalg.norm(V)
        H = (W@V + adj(W@V))/2
        T = (V + W@adj(V)@W)/2
        assert np.allclose(W@T,H)
        for j in [1,3,5]:
            z = T.copy()
            for _ in range((j-1)//2):
                z = z@W@T@W@T
            assert np.allclose(z,W@np.linalg.matrix_power(H,j))
            count += 1
    return count


def crossing():
    count = 0
    for n in range(2,10):
        S = swap(n)
        d = n*n
        for h in range(2,n+1):
            Q = np.diag([1.]*h+[0.]*(n-h))
            sub = np.kron(Q,Q)
            # Build the plus matrix by summing real singlet outer products.
            M = np.zeros((d,d))
            for i in range(h):
                for j in range(i):
                    v = np.eye(d)[n*i+j]-np.eye(d)[n*j+i]
                    M += np.outer(v,v)/2
            assert np.allclose(M,sub@(np.eye(d)-S)/2)
            R = h*(h-1)//2
            A,B = -n*M/sqrt(R),n*sub/h
            osr = lambda T: np.linalg.matrix_rank(T.reshape((n,)*4).transpose(0,2,1,3).reshape(d,d))
            assert osr(S)==d and osr(B)==1 and np.linalg.matrix_rank(A)==R
            assert abs(np.trace(S@A)/d-sqrt(R/d))<tol
            a = sqrt(R)/h
            assert abs(np.vdot(A,B)/d+a)<tol
            c = h*h/(4*R)
            for i in range(1,10):
                w = i/10
                b = 1-w
                p = 1/(1/b+1/(w*c))
                X = sqrt(p/c)*A+sqrt(p)*B
                assert np.allclose(X,sqrt(p)*n/h*S@sub)
                assert abs(np.trace(S@X)**2/(d*np.vdot(X,X))-h*h/d)<tol
                assert abs(np.vdot(X,X)/d-p)<tol
                count += 1
    return count


def flags():
    # Two-output erasure plus rejecting rows. Off-diagonal coherences
    # survive the phase twirl precisely between the two constant strings.
    strings = np.array(list(product([0,1],repeat=4)))
    phases = np.array([np.exp(2j*pi/3*(strings@np.array([*u,-sum(u)])))
                       for u in product(range(3),repeat=3)])
    mask = np.eye(16)
    mask[0,-1]=mask[-1,0]=1
    assert np.allclose(adj(phases)@phases/len(phases),mask)
    count = 0
    for h in [2,3,32,1024]:
        a = sqrt((h-1)/(2*h))
        for i in range(1,10):
            w,b=i/10,1-i/10
            for t in np.linspace(0,w,17):
                y = min(a*a*t, b*(w-t)/(w-t+a*a*t))
                C = np.sqrt([t/w,max(y,0)/b])
                G = np.outer(C,C)*np.array([[1,-a],[-a,1]])
                ev,U = np.linalg.eigh(np.eye(2)-G)
                assert ev.min()>=-tol
                R = np.diag(np.sqrt(np.maximum(ev,0)))@U.T
                assert np.allclose(G+R.T@R,np.eye(2))
                amps = np.vstack((C,R))
                block = np.array([np.prod(abs(amps[:,s])**.5,axis=1).sum() for s in strings])
                assert max(block)<=1+tol
                assert abs(block[0]-1)<tol and abs(block[-1]-1)<tol
                count += 1
    return count


def weights():
    count = 0
    for i in range(1,50):
        w = F(i,50)
        b = 1-w
        lower = w*b/(w+2*b)
        poly = lambda y: y*(w+2*b-y)-w*b
        assert poly(lower)<0 and poly(w/2)>0 and poly(b)>0
        # Exact rational comparisons between L, J and the two thresholds.
        for j in range(101):
            t = w*F(j,100)
            h = t/2
            y_outer = b*(w-t)/(w-h)
            y_inner = b*(w-t)/w
            assert 0<=y_inner<=y_outer<=b
            assert (h<=y_outer)==(poly(h)<=0)
            assert (h<=y_inner)==(h<=lower)
            assert (w-t)*(b-y_outer)==h*y_outer
            count += 1
    return count


if __name__ == "__main__":
    for fn in [central,codes,geometry,crossing,flags,weights]:
        print(fn.__name__,fn())
    print("All checks passed.")
