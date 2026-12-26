"""Numerical cross-checks for coherent erasure. Python 3.10+, NumPy.
The proofs of the optima do not depend on floating point tests.
"""
from itertools import product
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions.")
eye, kr, rt = np.eye, np.kron, np.sqrt
def check(left, right):
    np.testing.assert_allclose(left, right, atol=3e-12, rtol=3e-12)

def adj(a):
    return a.T.conj()

def pay(T):
    # Norm squared of the trace after optimal polar correction.
    return np.linalg.svd(T, compute_uv=False).sum()**2

def unassisted(d, q):
    I = eye(d+1)
    V = rt(q)*kr(I[:, :1], I[:, 1:]) + rt(1-q)*kr(I[:, 1:], I[:, :1])
    check(adj(V)@V, eye(d))
    rows = np.array([[1,*signs] for signs in product([1,-1],repeat=d)]) / rt(2**d)
    check(rows.T@rows, I)
    F = sum(pay(kr(row, I)@V) for row in rows)/d**2
    check(F, (rt(q+d*(1-q))+(d-1)*rt(q))**2/d**2)

    f = 1/d if q <= d/(1+d) else (1-q)/q
    g = 1-(d-1)*f
    ops = [kr(I[0], np.diag([0]+[rt(g)]*d))]
    for i in range(1,d+1):
        Y = np.array([1/d]+[f]*d)
        Y[i] = 0
        for sign in (-1,1):
            ops.append(kr((I[0]+sign*rt(d)*I[i])/rt(2), np.diag(rt(Y))))
    left = eye((d+1)**2)-sum(adj(T)@T for T in ops)
    check(left, np.diag(left.diagonal()))
    assert min(left.diagonal())>=-1e-12
    check(left@V, 0)
    F = sum(pay(T@V) for T in ops)/d**2
    check(F, (d+(d-1)*((d-1)*q+2*rt(d*q*(1-q))))/d**2 if q<=d/(1+d) else 1.)

def interactive(K, L, r):
    d,q=K*L,1-r
    if r<=1/L:
        a,b = 1/(K*q), (1-L*r)/(K*q)
    else:
        a,b = L/(K*(L-1)), 0.
    J = [kr(np.exp(2j*np.pi*j*np.arange(L)[:,None]/K)/rt(L),eye(K)) for j in range(K)]
    P = [t@adj(t) for t in J]
    check(sum(P),eye(d)*K/L)
    bells = []
    for h,t in product(range(K),repeat=2):
        bells.append((np.roll(eye(K),h,axis=1)
                     *np.exp(2j*np.pi*t*np.arange(K)/K)[:,None]).ravel()/rt(K))
    check(np.array(bells)@adj(np.array(bells)),eye(K*K))
    # S[j] is the first receiver operator, in block s=j-tau.
    S=[]
    for p in P:
        z=np.zeros((d+1,d+1),complex)
        z[0,0]=1/rt(K)
        z[1:,1:]=rt(a)*(eye(d)-p)+rt(b)*p
        S.append(z)
    check(sum(adj(t)@t for t in S),eye(d+1))
    F=0
    code_sum=np.zeros((d,d),complex)
    for tau in range(K):
        rows=[]
        for j,br,sign in product(range(K),bells,[1,-1]):
            env=np.zeros((d+1,K),complex)
            env[0,(j-tau)%K]=1/K
            env[1:]=(sign*rt(L/K)*br.conj()@kr(adj(J[j]),eye(K))).reshape(d,K)
            env/=rt(2)
            rows.append(env.ravel())
            # Contract the shared pair and both alternatives of the encoding.
            parts=[]
            for s in range(K):
                M=np.vstack((rt(r)*env[1:,s],rt(q)*env[0,s]*eye(d)))
                parts.append(S[(s+tau)%K]@M/rt(K))
            T=np.vstack(parts)
            B=q*a*(eye(d)-P[j])+(q*b+r*L/K)*P[j]
            check(adj(T)@T,B/(2*K**3))
            code_sum+=adj(T)@T
            F+=pay(T)/d**2
        check(adj(np.array(rows))@np.array(rows),eye((d+1)*K))
    check(code_sum,eye(d))
    check(F, 1. if r<=1/L else (rt(K*r)+rt((d-K)*q))**2/d)
    return F

if __name__=="__main__":
    for d,q in product(range(2,8),[0.,.13,.5,.666,2/3,.85,.99,1.]):
        unassisted(d,q)
    for K,L in [(2,2),(3,2),(3,3),(4,3),(4,4)]:
        grid=[0.,1/(2*L),1/L,1/L+1e-6,.85,1.]
        print(K,L,[round(interactive(K,L,r),10) for r in grid])
    print("All numerical checks passed.")
