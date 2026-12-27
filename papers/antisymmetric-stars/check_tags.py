"""Direct tensor test for the tagged five-tail constructions.

Requires NumPy.  The exact proof is in the article.  This test applies the
local filters to the four-site state and solves a finite Markov chain.
The matrices use tensor order A,C,B,D.  Active A and C are interchanged
as needed (the sign on the whole state has no physical significance).
"""
from itertools import combinations, permutations
import numpy as np
assert __debug__
s = np.sqrt(5.)
t,g,h,q = 1/s, (s-1)/2, (3-s)/2, 2/s
tails = set(range(1,6))
def near(a,b):
    assert np.allclose(a,b,rtol=1e-12,atol=1e-13), (np.linalg.norm(a-b),np.shape(a))

def labels(m):
    if m==3:
        I = np.eye(3)
        X = np.roll(I,1,axis=0)
        Z = np.diag(np.exp(2j*np.pi*np.arange(3)/3))
        return np.array([I,X,X@X,Z,Z@Z])
    assert m==4
    I = np.eye(2)
    X,Z = np.flipud(I),np.diag([1.,-1.])
    return np.array([np.eye(4),np.kron(X,I),np.kron(Z,I),np.kron(I,X),np.kron(I,Z)])

def vec(f): return np.array([1.]+[f(i) for i in sorted(tails)])
d = vec(lambda _: t)
def A(i,j): return vec(lambda x: g if x in (i,j) else 1/3)
def B(i): return vec(lambda x: g if x==i else h)
def C(k): return vec(lambda x: g/2 if x==k else .5)
def indicator(S): return vec(lambda x: float(x in S))
def mass(v): return np.vdot(v,v).real

def filter_op(parent,weighted_child):
    assert weighted_child.min() >= -1e-14
    assert (parent-weighted_child).min() >= -1e-14
    return np.sqrt(np.divide(np.maximum(weighted_child,0), parent,
                   out=np.zeros_like(parent),where=parent>0))

def act(psi,z,site):
    assert site in (0,1)
    return psi*(z[:,None,None,None] if site==0 else z[None,:,None,None])

def run(m):
    U = labels(m)
    near(U.reshape(5,-1)@U.reshape(5,-1).conj().T, m*np.eye(5))
    root = np.zeros((6,6,m,m),complex)
    for i in sorted(tails):
        near(U[i-1].conj().T@U[i-1],np.eye(m))
        root[0,i] = U[i-1]/np.sqrt(10*m)
        root[i,0] = -root[0,i]
    near(mass(root),1.)
    target = np.zeros((2,2,m,m),complex)
    target[0,1] = np.eye(m)/np.sqrt(2*m)
    target[1,0] = -target[0,1]
    def tensor(x,y): return act(act(root,np.sqrt(x/d),0),np.sqrt(y/d),1)
    def apply(psi,site,parent,weighted):
        near(np.sum(weighted,axis=0),parent)
        filters = [filter_op(parent,z) for z in weighted]
        near(np.sum(np.square(filters),axis=0),1.*(parent>0))
        out = [act(psi,z,site) for z in filters]
        near(sum(mass(p) for p in out),mass(psi))
        return out

    def close(psi,S,y):
        # A holds the indicator. C chooses a spoke or rejects.
        # Count the last turn only on a positive spoke.
        S = sorted(S)
        out = [y[i]*indicator({i}) for i in S]
        remaining = y.copy()
        remaining[[0]+S] = 0.
        parts = apply(psi,1,y,out+[remaining])
        success, cost = 0., mass(psi)
        for i,state in zip(S,parts):
            cost += mass(state)
            proj = indicator({i})
            win,loss = apply(state,0,indicator(S),[proj,indicator(S)-proj])
            clipped = win[[0,i]][:,[0,i]]
            near(mass(win),mass(clipped))
            final = np.einsum('ab,ijbd->ijad',U[i-1].conj().T,clipped)
            amp = np.vdot(target,final)
            near(final,amp*target)
            assert abs(amp)>1e-10
            success += mass(final)
        return success,cost

    # First label records who acts next. Keep each permutation separate.
    positions = {('root',0,0):(d,d)}
    for i,j in combinations(sorted(tails),2):
        positions['start',i,j] = (d,A(i,j))
    for i,j in permutations(sorted(tails),2):
        positions['a',i,j] = (A(i,j),B(i))
        positions['b',i,j] = (B(i),C(j))
        positions['c',i,j] = (C(j),A(i,j))
    def choices(stage,i,j):
        other = sorted(tails-{i,j})
        if stage=='root':
            cont = [(.1,('start',u,v)) for u,v in combinations(sorted(tails),2)]
            exit_list = []
        if stage=='start':
            cont = [(q/2,('a',i,j)), (q/2,('a',j,i))]
            exit_list = [(1-q,other)]
        if stage=='a':
            cont = [(2*h/3,('b',i,k)) for k in other]
            exit_list = [(1-2*h,(i,j))]
        if stage=='b':
            cont = [(g,('c',i,j))]
            exit_list = [(h*g/3,(i,k)) for k in other]
            exit_list += [(h*h/3,S) for S in combinations(other,2)]
        if stage=='c':
            cont = [((1+g)/2,('a',i,j))]
            exit_list = [((1-g)/2,other)]
        return cont,exit_list

    n = len(positions)
    indices = {key:i for i,key in enumerate(positions)}
    T = np.zeros((n,n))
    p,turns = np.zeros(n),np.ones(n)
    for key,(x,y) in positions.items():
        i = indices[key]
        cont,exit_list = choices(*key)
        psi = tensor(x,y)
        scale = np.sqrt(mass(psi))
        weighted = [w*positions[dest][1] for w,dest in cont]
        weighted += [w*indicator(S) for w,S in exit_list]
        parts = apply(psi/scale,0,x,weighted)
        for state,(w,dest) in zip(parts,cont):
            nxt = tensor(*positions[dest])
            near(-np.swapaxes(state,0,1)*scale,nxt*np.sqrt(w))
            T[i,indices[dest]] += mass(state)
        for state,(w,S) in zip(parts[len(cont):],exit_list):
            gain,extra = close(state,S,y)
            p[i] += gain
            turns[i] += extra
    assert max(abs(np.linalg.eigvals(T)))<1
    success,mean = np.linalg.solve(np.eye(n)-T,np.stack((p,turns),axis=1))[0]
    near(success,t)
    near(mean,(9+27*s)/10)
    for j in range(21):
        cash = np.zeros(n)
        for _ in range(2+3*j): cash = p+T@cash
        near(cash[0],(1-q*h**j)*t)
    print(f"m={m}, {n} transient states, success {success:.13f}, mean {mean:.13f}, 21 truncations OK")

if __name__ == '__main__':
    run(3)
    run(4)
