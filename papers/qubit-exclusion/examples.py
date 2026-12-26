"""Numerical examples for the channel, its optimal duration and exclusion.
Requires Python 3 and NumPy. The proof certificate is check_minors.py.
"""
import argparse
import numpy as np

TERMS = ('ph', 'pu', 'hp', 'zp', 'oh', 'oz', 'ho', 'uo', 'uu')
LEFT = (0, 1, 1, 1, 0, 1, 0, 0, -1)
RIGHT = (-1, 1, 0, -1, 0, -1, 0, -1, 0)


def project(v):
    return np.outer(v, v.conj())


def frame(q, g):
    L = np.sqrt(q*q + 2*q*g*g)
    h = q + g*g
    R = np.array([[1., -q/L], [0., h/L]]) / np.sqrt(h)
    return np.array([[g, 0.], [0., 1.], [1., 1.]]) @ R


def turn(t):
    return np.array([[1., -t], [t, 1.]]) / np.sqrt(1+t*t)


def channel(n):
    u,p,o = frame(n, 8*n/(32*n-1))
    zero = np.zeros(2)
    raw = {k:np.stack(v) for k,v in
           zip('upohz',[(u,zero),(p,zero),(o,zero),(p,o),(u,o)])}
    lo = n*(n-1)/2
    w = (lo+n,n,lo,n,lo,n,lo,n,1)
    kraus = []
    rays = []
    for l,((s,r),t,v) in enumerate(zip(TERMS,LEFT,RIGHT)):
        A,B = turn(t) @ raw[s],turn(v) @ raw[r]
        kraus.append(np.sqrt(w[l])*np.kron(A,B))
        if w[l] != 0:
            rays.append(np.kron(A.flatten(),B.flatten()))
    np.testing.assert_allclose(sum(K.T @ K for K in kraus),np.eye(4),atol=1e-12)
    assert np.linalg.matrix_rank(rays)==(6 if n==1 else 9)
    g = 8*n/(32*n-1)
    np.testing.assert_allclose(sum(K[3,0]**2 for K in kraus),
                               n*(1-g)**2/(4*(n+g*g)**2),rtol=1e-12)

    # Reconstruct each emission and the exact time when its branch stops.
    U,P,O = (project(x) for x in (u,p,o))
    H,Z = P+O,U+O
    bins=np.zeros((4*n+1,4,4))
    def add(j,x,y):
        bins[j]+=np.kron(x,y)
    W = []
    for k in range(n,0,-1):
        i=4*(n-k)
        x=U+k*H
        z=Z+(k-1)*H
        y=U+(k-1)*H
        W.extend([np.kron(a,b) for a,b in ((x,x),(z,x),(z,z),(y,z))])
        add(i+2,P,x)
        add(i+2+(k>1),z,P)
        add(i+3+(k>1),O,z)
        add(i+4+(k>1),y,O)
    add(4*n,U,U)
    tails=np.cumsum(bins[::-1],axis=0)[::-1][1:]
    target=np.array([np.eye(4)]+W[:4*n-3]+W[-2:])
    np.testing.assert_allclose(tails,target,atol=5e-13,rtol=2e-12)
    probs = np.trace(tails,axis1=1,axis2=2)/4
    a,r = np.trace(U)/2,np.trace(P)/2
    b=(1-a)/n
    x=a+b*np.arange(1,n+1)
    mean = 1-x[0]*(x[0]-r)+np.sum(4*x*x-(4*r+b)*x+r*r+b*r)
    np.testing.assert_allclose(probs.sum(),mean,atol=1e-13,rtol=2e-12)
    return probs


def exclusion(q):
    U,P,O = frame(q,q)
    Hp,Hm,Zp,Zm=P+1j*O,P-1j*O,U+1j*O,U-1j*O
    m=q*(q-1)/2
    j=q*(q+1)/2
    groups=[
        ((j/2,P,Hp),(m/2,Hp,P)),
        ((j/2,P,Hm),(m,O,Hp)),
        ((q,P,U),(q/2,Zm,P)),
        ((q/2,Zp,P),(m/2,Hp,O)),
        (((q+m/q)/2,O,Zp),(m/2,Hm,O)),
        (((q-m/q)/2,O,Zm),(q,U,O)),
        ((1,U,U),(m/2,Hm,P))]
    def perp(v):
        return np.eye(2)-project(v)/np.vdot(v,v)
    effects=[]; states=[]
    for (x,a,b),(y,c,d) in groups:
        E=x*project(np.kron(a,b))+y*project(np.kron(c,d))
        rho=(np.kron(perp(a),perp(d))+np.kron(perp(c),perp(b)))/2
        assert min(x,y)>=0 and max(x,y)>0
        assert np.linalg.matrix_rank(rho,tol=1e-11)==2
        np.testing.assert_allclose(np.trace(rho),1,atol=1e-13)
        np.testing.assert_allclose(E @ rho,0,atol=1e-12)
        states.append(rho);effects.append(E)
    np.testing.assert_allclose(sum(effects),np.eye(4),atol=1e-12)
    assert all(np.linalg.norm(x-y)>1e-9 for i,x in enumerate(states) for y in states[:i])
    return effects, states


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int,nargs='*',default=[1,2,5,10,50,100])
    args=parser.parse_args()
    print('   n   worst        mean(I/4)       Pr(T>2n | I/4)')
    for n in args.n:
        if not 1<=n<=2000:
            parser.error('Use 1 <= n <= 2000 for these floating-point examples.')
        a=channel(n)
        exclusion(n)
        exclusion(n+0.5)
        print(f'{n:4d} {4*n:7d} {a.sum():16.9f} {a[2*n]:19.9f}')
    print('OK. Measurement identities checked also at the intervening half integers.')


if __name__=='__main__':
    main()
