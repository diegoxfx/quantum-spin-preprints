"""Independent dense cross-checks. This file uses NumPy, not interval proof."""
import itertools
import numpy as np

def same(a,b):
    np.testing.assert_allclose(a,b,atol=8e-12,rtol=2e-11)

def outer(x):
    return np.outer(x,x.conj())

def gamma(a,n):
    return a.reshape(n,n,n,n).transpose(0,3,2,1).reshape(n*n,n*n)

def sectors(K):
    d=len(K)
    n=2*d
    U=np.zeros((n*n,n*n),complex)
    for i,j in itertools.product(range(d),repeat=2):
        U[n*i+j+d,n*(j+d)+i]=K[i,j]
    V=gamma(U,n)/np.sqrt(d)
    def pair(T):
        D=T@T.conj().T+T.conj().T@T
        R=T+T.conj().T
        return (D+R)/2,(D-R)/2
    p,m=pair(V)
    q,e=pair(U)
    return p,m,q,e,np.eye(n*n)-p-m-q-e

def mix(projections,weights):
    return sum(w*P/np.trace(P).real for w,P in zip(weights,projections) if w!=0)

def hadamard(K):
    d=len(K); n=2*d
    pro=sectors(K)
    p,m,q,e,o=pro
    for j,T in enumerate(pro):
        same(T,T.T.conj()); same(T@T,T)
        for Z in pro[:j]:
            same(T@Z,0)
    a=(1+1/np.sqrt(d))/4
    Q=np.sqrt(d)/(1+np.sqrt(d))
    rho=mix(pro,[1-Q,0,Q,0,0])
    same(gamma(rho,n),rho)
    alt=mix(pro,[a,.5-a,.5,0,0])
    actual=np.zeros_like(alt)
    basis=np.eye(n)
    for i,j in itertools.product(range(d),repeat=2):
        for t in [-1,1]:
            h=np.kron(basis[i]+t*np.conj(K[i,j])*basis[d+j],basis[i]+t*basis[d+j])/2
            actual+=outer(h)/(2*d*d)
    same(alt,actual)
    same(rho,alt@((1-Q)/a*p+2*Q*q))
    print("orthogonal projections, partial transpose, product comparison d =", d)

s=np.sqrt(2.)
K=np.array([[1.,1.],[-1.,1.]])
p,m,q,e,o=pro=sectors(K)
A=np.eye(16)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.])
Y=1j*X@Z
I=np.eye(2)

def tensor(a,b,c,d):
    return np.kron(np.kron(a,b),np.kron(c,d))

F=(tensor(X,I,X,I)+tensor(I,X,I,X))/2
G=(tensor(Z,I,I,Z)+tensor(I,Z,Z,I))/2
H=F+G
C=tensor(Y,Y,Y,Y)
Y12=tensor(Y,Y,I,I)
re=np.array([[1,0,0,1],[0,1,1,0],[0,-1,1,0],[1,0,0,-1]])/s
R=np.kron(re,re)

def rotations():
    signs=np.array(list(itertools.product([-1,1],repeat=4)))
    sign_average=sum(np.kron(outer(x),outer(x)) for x in signs)/16
    permutations=[]
    for swap,rev0,rev1 in itertools.product(range(2),repeat=3):
        perm=[((i//2)^swap)*2+((i%2)^(rev1 if i>=2 else rev0)) for i in range(4)]
        def edge(i,j):
            if i>j: i,j=j,i
            return K[i,j-2]
        D=next(x for x in signs if all(x[i]*x[j]*edge(i,j)==edge(perm[i],perm[j])
              for i in range(2) for j in range(2,4)))
        U=np.eye(4)[:,perm]
        permutations.append(np.kron(U*D,U))
    def twirl(z):
        temp=z*sign_average
        return sum(a@temp@a.T for a in permutations)/8
    return twirl

def coords(z):
    a,b,c,d,r=[np.trace(z@P).real for P in pro]
    return np.array([a+b,r,c+d,(a-b)/s,(c-d)/2])

def fine_readout(state,t,k):
    # Physical joint PVM, computed without using the sector formula.
    XX=np.kron(X,X)
    YZ=np.kron(Y,Z)
    same(XX@YZ,YZ@XX)
    V=np.cosh(s*t); w=np.sinh(s*t)/s
    b=np.exp(2*k*t)*np.cosh(t); y=np.exp(2*k*t)*np.sinh(t)
    D=V+1+2*b
    for j in range(2):
        M=re[:,[j,j+2]]
        same(XX@M,(-1)**j*M)
        same(YZ@M,M@Y)
        both=np.kron(M,M)
        sel=both.T@state@both
        ps=np.trace(sel).real
        same(2*ps,(V+b)/D)
        zz=sel/ps
        same(zz,np.array([[V,0,0,w],[0,b,y,0],[0,y,b,0],[w,0,0,V]])/(2*(V+b)))
        eig=np.array([V+w,b-y,b+y,V-w])/(2*(V+b))
        same(np.linalg.eigvalsh(zz),np.sort(eig))
        Ybasis=np.array([[1,1],[1j,-1j]])/s
        pairs=np.kron(Ybasis,Ybasis[:,::-1])
        gram=pairs.conj().T@zz@pairs
        same(np.diag(gram),np.repeat(eig.reshape(2,2).sum(axis=1)/2,2)[[0,2,3,1]])
        same(abs(gram[0,3]),abs(eig[0]-eig[1])/2)
        same(abs(gram[1,2]),abs(eig[2]-eig[3])/2)
        same(gram[np.ix_([0,3],[1,2])],0)

def test_physical():
    same(R.T@H@R,s*(p-m)+q-e)
    same(R.T@C@R,A-2*(q+e))
    same(H@Y12+Y12@H,0)
    same(H@H,F@F+G@G)
    same(H@C,C@H)
    for sign in [1,-1]:
        M=((F@F+sign*F)/2+(G@G+sign*G)/2)/2
        same(M,(H@H+sign*H)/4)
    twirl=rotations()
    rng=np.random.default_rng(17172)
    for _ in range(15):
        v=rng.normal(size=16)+1j*rng.normal(size=16)
        z=outer(v)
        a=twirl(z)
        same(a,mix(pro,[np.trace(P@z) for P in pro]))
        same(gamma(a,4),twirl(gamma(z,4)))
    for v,target in [
        (np.array([1/np.sqrt(s),0,1/s,1/s]),[1,.5,s,1/s,1/s]),
        (np.array([1/s,0,.5,.5]),[.375,.125,.5,.25,.25])]:
        same(coords(twirl(outer(np.kron(v,v)))),target)
    M=np.zeros((4,4))
    M[0,0]=-3;M[2:,2:]=2
    same(np.linalg.matrix_rank(M),2)
    for k,t in [(.119,2),(.16,3.678),(.18,6.39274),(.16,.88915),(.16,2),(.16,4),(.119,3.9),(.16,7.3566),(.0814559076,1.74570155)]:
        lam,U=np.linalg.eigh(H-k*C)
        state=(U*np.exp(t*lam))@U.conj().T
        state/=np.trace(state)
        fine_readout(state,t,k)
        rho=R.T@state@R
        V=np.cosh(s*t); w=np.sinh(s*t)/s
        b=np.exp(2*k*t)*np.cosh(t); y=np.exp(2*k*t)*np.sinh(t)
        D=V+1+2*b
        same(coords(rho)*D,[V,1,2*b,w,y])
        same(coords(gamma(rho,4))*D,[V,1,2*b,y,w])
        same(twirl(rho),rho)
        same((M.ravel()@gamma(rho,4)@M.ravel())*(4*D),17*V+8-24*y)
        same(np.linalg.eigvalsh(gamma(rho,4))[0],min(1,V-s*y,b-w)/(4*D))
        h=np.trace(state@H).real
        for site in range(4):
            partial=lambda B:np.trace(B.reshape((2,)*8),axis1=site,axis2=site+4)
            same(partial(state),partial((A+h*H)/16))
    print("Hamiltonian, both readouts, twirl, PPT, score POVM, marginals and witnesses pass")

if __name__=="__main__":
    for d in range(2,7):
        jj=np.arange(d)
        hadamard(np.exp(2j*np.pi*np.outer(jj,jj)/d))
    hadamard(K)
    test_physical()
    print("PASS")
