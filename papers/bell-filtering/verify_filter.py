"""Regression checks for Bell filtering and the cycle experiment (NumPy)."""
import numpy as np
from itertools import combinations, product
from fractions import Fraction as R
from math import sin, cos, sqrt, log, exp, asinh
from bell_filter import cycle_fidelity, optimal_fidelity, exceeds_half

I = np.eye(2)
J = np.array([[0.,1.],[-1.,0.]])
Z = np.diag([1.,-1.])
Q = np.column_stack([x.flatten() for x in (I,1j*Z,1j*I[::-1],J)])/sqrt(2)
Y = np.einsum("ac,bd->abcd",I,I)/2
K4 = np.kron(np.kron(J,J),np.kron(J,J))
rng = np.random.default_rng(227868)


def check(x,y,tol=5e-10):
    if not np.allclose(x,y,atol=tol,rtol=tol):
        raise AssertionError((x,y))


def magic(t):
    return Q.conj().T@t.transpose(0,2,1,3).reshape((4,4))@Q.conj()


def physical(a):
    return (Q@a@Q.T).reshape((2,)*4).transpose(0,2,1,3)


def random_unitary():
    return np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]


def exact_tests():
    # A scalar eigenvalue with the same algebraic multiplicity but different
    # Jordan lengths, and mixed-phase rational checks.
    roots = [[(1,0,3,k)] for k in (1,2,3)]
    a = [optimal_fidelity(r) for r in roots]
    assert a == [R(1,2), R(7,12), R(2,3)]
    v = np.array([1.,1j,0.])
    e = np.array([0.,0.,1.])
    n = np.outer(e,v)+np.outer(v,e)
    check(n@n@n,np.zeros((3,3)))
    assert np.linalg.norm(n@n)>1
    A = np.eye(3)+n
    check((A@A.T-np.eye(3))@(A@A.T-np.eye(3)),4*n@n)
    print("One root, length 1 / 2 / 3:",*[str(i) for i in a])
    for i in range(1,10):
        c = R(i,10)
        f = optimal_fidelity([(1,0,1,1),(c,0,2,1)])
        check(float(f),cycle_fidelity(1, float(2*c*c-1)))
    assert optimal_fidelity([(1,0,4,1)],product_cut=True)==R(1,4)
    spectra = [
        [(1,2,1,1),(2,-1,1,1),(1,1,1,1),(1,0,1,1)],
        [(3,1,2,2),(1,-2,2,1)],
        [(1,-1,3,1),(1,0,1,1)],
        [(1,0,1,1),(0,1,1,1)],
        [(1,2,2,2)],
        [(0,3,1,1),(1,0,1,1),(R(1,2),0,2,1)]
    ]
    for spec in spectra:
        f = optimal_fidelity(spec)
        assert (f>R(1,2))==exceeds_half(spec)
        # Compare with independent evaluation of the continuous formula.
        d = np.array([complex(p,q) for p,q,m,k in spec for _ in range(k)])
        mass = float(sum(m*(p*p+q*q) for p,q,m,k in spec))
        mu = abs((d*np.exp(1j*np.linspace(0,np.pi,1441))[:,None]).real)
        h = mu.max(axis=1)[:,None]*np.linspace(0,1,301)
        a = h + np.maximum(0,mu[:,None,:]-h[:,:,None]).sum(axis=-1)
        den = mass+2*(a*a-h*h-np.maximum(0,mu[:,None,:]**2-h[:,:,None]**2).sum(axis=-1))
        val = max(.5,np.max(a*a/den))
        assert -1e-10 <= float(f)-val < 1e-4
    print("Exact face search, strict criterion and phase grids: passed")


def matrix_cycle():
    # Independent coefficient extraction by 2^4 principal minors.
    for _ in range(20):
        m,n,r,s = rng.normal(size=(4,2,2))+1j*rng.normal(size=(4,2,2))
        H = np.zeros((8,8),complex)
        for j,link in enumerate([m.conj(),s.T,n.conj(),r.T]):
            k = (j+1)%4
            H[2*j:2*j+2,2*k:2*k+2] = link
        H += H.T.conj().copy()
        coeff = 0
        for word in product([0,1],repeat=4):
            rows = np.arange(0,8,2)+word
            coeff += np.linalg.det(H[np.ix_(rows,rows)])
        v = np.einsum("ab,cd->abcd",m,n)-np.einsum("ad,cb->abcd",r,s)
        check(coeff,np.linalg.norm(v)**2)
    print("Mixed principal coefficient: passed")

def signs_and_copies():
    D = np.einsum("ab,cd->abcd",I,I)
    values = []
    for W in [Z,1j*Z,I,-I]+[random_unitary() for _ in range(60)]:
        t,d = np.trace(W),np.linalg.det(W)
        c = sqrt(max(0.,(1+d.real)/2))
        E = np.einsum("ad,cb->abcd",W,I)
        for z in (1,1j,(1+1j)/sqrt(2)):
            P,M = (D+z*E).ravel(),(D-z*E).ravel()
            a,b = np.linalg.norm(P)**2,np.linalg.norm(M)**2
            check((a-b)/16,(z*t).real/4)
            # Joint event probability, not conditioned on opposite parities.
            singlet = abs((P/sqrt(a))@K4@(M/sqrt(b))/4)**2
            event = 2*(a/16)*(b/16)*singlet
            check(event,abs(1-z*z*d)**2/128)
            if z==1j:
                check(32*event,c*c)
        # Optimize the remaining unitary by trace duality at the two signs.
        S = W/np.sqrt(complex(d))
        candidate=max(sum(np.linalg.svd(W+s*S,compute_uv=False))**2 for s in [1,-1])
        fu = (1+c)/(4+t.real)
        check(candidate/(4*(8+2*t.real)),fu)
        for _ in range(5):
            V = random_unitary()
            assert sum(np.linalg.svd(V.conj()@V+W,compute_uv=False))**2 <= candidate+1e-10
        values.append(fu)
    check(values[:4],[.25,.5,1/3,1.])
    print("Signs, determinant measurement, local-unitary fidelity: passed")


def probability():
    # The canonical data state is supplied in the magic basis.
    for alpha in (.3,.1,.03,.01,.003):
        c = cos(alpha/2)
        S = 1+c
        x = 2*S/(2*S*S-1)
        t = (1/x-1)/(1-c)
        g = asinh(sqrt(t))
        f = cycle_fidelity(1,cos(alpha))
        b = 1+2*c*c
        d = physical(np.diag([1,c,c,0])/sqrt(b))
        check(abs(d[1,1,1,1])**2,(1-c)**2/(4*b))
        filt = np.array([1.,exp(-g)])
        out = np.einsum('a,b,c,d,abcd->abcd',filt,filt,filt,filt,d)
        p = np.linalg.norm(out)**2
        check(abs(np.vdot(Y,out))**2/p,f)
        check(p/(exp(-4*g)/(b*x*x*f)),1.,1e-8)
        assert p <= 4*(1-c)**2/(3*b*(sqrt(f)-sqrt(1-f))**2)
        print(f"alpha={alpha:.3g}    fidelity={f:.10f}    single_filter_p/alpha^4={p/alpha**4:.10f}")
    check((p/alpha**4)/(7/2304),1.,1e-4)


def cyclic_root():
    # Realization of a repeated Jordan chain via real residues on the imaginary axis.
    for roots in ([1.,1.,1.],[1.+2j,1.+2j,.6-1j],[.25,1j+.7,.1-.2j,2.]):
        roots = np.asarray(roots,complex)
        cp = np.poly(roots)
        cq = (cp+np.poly(-np.conj(roots)))/2
        eig = np.roots(cq)
        check(eig.real,0)
        r = -np.polyval(cp,eig)/np.polyval(np.polyder(cq),eig)
        assert min(r.real)>0
        check(r.imag,0)
        check(r.real.sum(),roots.real.sum())
        G = np.diag(eig)+np.outer(np.sqrt(r.real),np.sqrt(r.real))
        check(np.poly(G),cp,1e-7)
        for x in set(roots):
            assert np.linalg.matrix_rank(G-x*np.eye(len(roots)),tol=1e-7)==len(roots)-1
    print("Cyclic blocks and residues: passed")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check(magic(Y),np.diag([1,0,0,0]))
    exact_tests()
    matrix_cycle()
    signs_and_copies()
    probability()
    cyclic_root()
    print("All checks passed.")
