"""Finite checks of the recursive erasure decoder. Python 3.10+, NumPy."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from functools import lru_cache
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions.")

def adj(a):
    return a.conj().T

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-12,atol=2e-12)

def pair(d,eps):
    """Columns for basis states of the coupled encoders and both completions."""
    n=d*d
    w=np.exp(2j*np.pi/d)
    B=np.zeros((n,n),complex)
    env=np.zeros_like(B)
    U=np.zeros((n,d,d),complex)
    for h,k,x in product(range(d),repeat=3):
        i=d*h+k
        B[d*x+(eps*x+h)%d,i]=w**(k*x)/np.sqrt(d)
        env[d*x+(h+2*eps*x)%d,i]=w**(-k*x)/np.sqrt(d)
        U[i,(h-2*eps*x)%d,x]=w**(k*x)
    close(adj(env)@env,np.eye(n))
    close(adj(B)@B,np.eye(n))
    close(U.reshape(n,n)@adj(U.reshape(n,n)),d*np.eye(n))
    for op in U:
        close(adj(op)@op,np.eye(d))
    for s in range(d):
        state=np.zeros((n,d,n),complex)
        for x,y in product(range(d),repeat=2):
            lost=(x+s)%d
            pending=(x+2*s)%d
            T=(y-eps*pending)%d
            last=(y+eps*pending)%d
            state[d*x+y,T,d*lost+last]=1/d
        # Every Bell outcome and every environment amplitude.
        projected=(adj(B)@state.reshape(n,-1)).reshape(n,d,n)
        close(projected,U[:,:,s,None]*env.T[:,None,:]/d)
    return B,U

for d in (3,5,7,9):
    minus,Um=pair(d,-1)
    plus,Up=pair(d,1)
    close(abs(adj(minus)@plus),np.ones((d*d,d*d))/d)
    if d==3:
        for i,j in product(range(9),repeat=2):
            h,k=divmod(i,3)
            a,b=divmod(j,3)
            delta=3*((a+h)%3)+(b+k)%3
            close(adj(Up[delta])@Up[i]@Up[j],
                  np.exp(2j*np.pi*k*a/3)*np.eye(3))
        for U in (Um,Up):
            for i,j in product(range(9),repeat=2):
                if i==j: continue
                V=adj(U[i])@U[j]
                close(V@V@V,np.eye(3))
                close(np.trace(V),0)
    print('Checked the two completions in dimension',d)

def measurement(d,m,prior):
    minus,_=pair(d,-1)
    plus,_=pair(d,1)
    n=d*d
    H=minus.T@plus.conj()
    if m==d:
        S=np.arange(0,n,d)
        T=np.arange(d)
    else:
        S=T=np.arange(m)
    D=np.eye(m)
    E=np.sqrt(n/m)*H[np.ix_(S,T)].conj()
    close(adj(E)@E,np.eye(m))
    A=np.column_stack([np.kron(minus[:,i].conj(),D[:,j]) for j,i in enumerate(S)])
    C=np.column_stack([np.kron(plus[:,i].conj(),E[:,j]) for j,i in enumerate(T)])
    close(adj(A)@C,np.ones((m,m))/np.sqrt(m*n))
    ev,vec=np.linalg.eigh(prior*(A@adj(A))+(1-prior)*(C@adj(C)))
    target=(1+np.sqrt((2*prior-1)**2+4*prior*(1-prior)*m/n))/2
    close(ev[-1],target)
    K=vec[:,-1].reshape(n,m).T
    complete=np.zeros((n,n),complex)
    scores=np.zeros(2)
    shifts=np.roll(np.eye(d),1,axis=0)
    phases=np.diag(np.exp(2j*np.pi*np.arange(d)/d))
    powers=[np.linalg.matrix_power(shifts,h)@np.linalg.matrix_power(phases,k)
            for h,k in product(range(d),repeat=2)]
    for V,W in product(powers,repeat=2):
        U=np.kron(V,W)
        A0=K@U/np.sqrt(n)
        complete+=adj(A0)@A0
        for j,(basis,ids,meas) in enumerate(((minus,S,D),(plus,T,E))):
            # Find the labels selected before relabelling this record.
            overlaps=abs(adj(basis[:,ids])@U@basis)
            incoming=overlaps.argmax(axis=1)
            close(overlaps.max(axis=1),np.ones(m))
            prob=abs(np.diag(adj(meas)@A0@basis[:,incoming]))**2
            scores[j]+=prob.sum()/n
    close(complete,np.eye(n))
    close(np.array([prior,1-prior])@scores,target)
    return scores

for m in (1,3,9):
    for p in (.01,.2,.5,.9):
        scores=measurement(3,m,p)
        if p==.5: print('Equal-prior branch scores for m =',m,scores)

# Independent probability recursions, using arbitrary-precision fractions.
def via_sum(n,p,M):
    return sum((1-p)*p**(j-1)*sum(comb(n-j,k)*(1-p)**k*p**(n-j-k)
                                   for k in range(j,n-j+1))
               for j in range(1,min(M-1,n//2)+1))

def via_chain(n,p,M,release):
    @lru_cache(None)
    def f(left,kept,second):
        if left==0 or kept>=M:
            return Q(0)
        if second:
            after=0 if release and kept==2 else kept
            return 1-p+p*f(left-1,after,False)
        return p*f(left-1,kept,False)+(1-p)*f(left-1,kept+1,True)
    return f(n,0,False)

for p in [Q(0),Q(1,20),Q(1,5),Q(1,2),Q(4,5),Q(99,100)]:
    for n in range(31):
        for M in range(2,8):
            assert via_chain(n,p,M,False)==via_sum(n,p,M)
        assert via_chain(n,p,3,True)==via_sum(n,p,n+2)
rows=[(4,89600000,89600000),(6,95539200,97177600),
      (8,95973376,99250176),(10,95998607,99802317)]
for n,a,b in rows:
    p=Q(1,5)
    base,online=via_chain(n,p,3,False),via_chain(n,p,3,True)
    assert abs(10**8*base-a)<Q(1,2) and abs(10**8*online-b)<Q(1,2)
    print('deadline',n,'store all',base,'online',online)
print('All transport checks passed')
