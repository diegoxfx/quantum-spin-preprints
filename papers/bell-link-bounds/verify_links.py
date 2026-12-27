"""Independent examples for Sharp bounds from link spectra in a coherent Bell square.

Run python -B verify_links.py with Python 3.10+ and NumPy.
All the mathematical arguments are analytic. No optimization library is needed.
"""
from itertools import product
from math import sqrt
import numpy as np

rng = np.random.default_rng(270112)
I = np.eye(2)
J = np.array([[0.,1.],[-1.,0.]])
U = I[::-1]
# Each edge is (row vertex, column vertex, flag, assigned vertex).
edges = ((0,1,0,0),(2,3,0,2),(0,3,1,3),(2,1,1,1))


def same(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-9,atol=2e-10)


def matrices(b):
    x = np.diag([sqrt(b),1.])
    y = np.diag([1.,sqrt(b)])
    return [np.c_[x,x@J],np.c_[I,I],np.c_[y,y@J],np.c_[I,I]]


def block(m,f):
    return m[:,2*f:2*f+2]


def links(ops):
    return [block(ops[i],f)@block(ops[j],f).T for i,j,f,_ in edges]


def ratios(ops):
    return np.array([(s[0]/s[1])**2 for s in
                     [np.linalg.svd(m,compute_uv=False) for m in links(ops)]])


def vectors(ops):
    m,n,r,s = links(ops)
    return (np.einsum('ab,cd->abcd',m,n)/2,
            np.einsum('ad,cb->abcd',r,s)/2)


def weights(ops):
    x,y = vectors(ops)
    return np.vdot(x,x).real,np.vdot(y,y).real,np.vdot(x,y).real


def project(ops):
    x,y = vectors([m[:2] for m in ops])
    state = (x+y)/sqrt(2)
    ideal = np.einsum('ac,bd->abcd',I,I)/2
    same(state,np.vdot(ideal,state)*ideal)
    return np.vdot(state,state).real


def make_record(b,des):
    orig = matrices(b)
    rows = np.zeros((4,4))
    for k,(i,j,f,v) in enumerate(edges):
        o = i if v==j else j
        T = block(orig[v],f)@block(orig[o],f).T
        _,s,Vt = np.linalg.svd(T)
        same(s,[sqrt(b),1.])
        rows[v,2*f:2*f+2] = sqrt(max(0.,des[k]-b))*Vt[0] @ np.linalg.inv(block(orig[o],f).T)
    ops = [np.vstack([m,row]) for m,row in zip(orig,rows)]
    same(ratios(ops),des)
    return ops


def cost(b,ts):
    m,n,r,s = np.maximum(ts,b)
    return (1+m)*(1+n),(1+r)*(1+s)


def construct(b,ts,mu=None):
    a = np.maximum(np.array(ts,dtype=float),b)
    A,B = cost(b,ts)
    if mu is not None:
        total = max(A/mu,B/(1-mu))
        a[0] = max(a[0],mu*total/(1+a[1])-1)
        a[2] = max(a[2],(1-mu)*total/(1+a[3])-1)
    ops = make_record(b,a)
    m,n,_ = weights(ops)
    same(4*project(ops)/((m+n)/2),
         16*b/(A+B) if mu is None else 16*b*min(mu/A,(1-mu)/B))
    if mu is not None:
        same(m/(m+n),mu)
    for eps in (0.,.025):
        rho = 1+eps**2
        s = sqrt(b)
        M,N,R,S = np.sqrt(np.maximum(0.,rho*a-b))
        ext = [np.array([[M,0],[0,eps]]),np.array([[S/s,0],[0,eps]]),
               np.array([[0,N],[eps,0]]),np.array([[0,R/s],[eps,0]])]
        z = np.zeros((2,2))
        test = [np.vstack([h,np.c_[z,x] if j%2 else np.c_[x,z]])
                for j,(x,h) in enumerate(zip(ext,matrices(b)))]
        for op in test:
            assert (np.linalg.matrix_rank(op)==4)==(eps!=0)
        same(ratios(test),a)
        same(weights(test)[:2],rho**2*np.array([m,n]))
        same(project(test),b/2)
    # Scaling to contractions leaves both quantities unchanged.
    scaled = [x/np.linalg.norm(x,ord=2) for x in ops]
    x,y,_ = weights(scaled)
    same(project(scaled)/(x+y),project(ops)/(m+n))
    same(m/(m+n),x/(x+y))


def exercise():
    for j in range(175):
        ts = 1+rng.uniform(0,11,size=4)
        t = ts[0]
        b = min(t,sqrt(t+2))
        A,B = cost(b,[t,1,1,1])
        same(16*b/(A+B),8*t/(1+t)**2 if t<=2 else 16/(1+sqrt(t+2))**2)
        construct(b,[t,1,1,1])
        s = rng.uniform(1,10)
        construct(s,ts)
        construct(s,ts,rng.uniform(.01,.99))
    for b,t in [(1,1),(2,2),(3,7)]:
        construct(b,[t,1,1,1])
    construct(5,[5,1,1,1],.4)
    print("Threshold, posterior and projection constructions: passed")


def complete_example():
    a,b,c,d = matrices(3)
    a = np.vstack([a,[sqrt(3),0,0,0]])
    def pair(m,u,sign,z=1):
        return np.c_[m[:,:2]@u,sign*z*m[:,2:]@u]
    ops = [
        [sqrt(p/14)*pair(a,u,s,z) for u,s,(z,p) in product(
            (I,U),(1,-1),((1,.75),(2,.25)))],
        [pair(b,I,s)/sqrt(2) for s in (1,-1)],
        [pair(c,u,s)/sqrt(8) for u,s in product((I,U),(1,-1))],
        [pair(d,I,s)/sqrt(2) for s in (1,-1)]]
    for local in ops:
        same(sum(x.T@x for x in local),np.eye(4))
    count = 0
    totals = np.zeros(3)
    for record in product(*ops):
        same(ratios(record),[6,3,3,3])
        m,n,cross = weights(record)
        totals += [m,n,cross]
        if count==0:
            h = project(record)
            same(8*h/(m+n),12/11)
            assert ((m+n)/2-.4*cross)/h>4.01
        count += 1
    same(totals,[1,1,0])
    assert count==128
    print("Four instruments, all 128 records, constructive success: passed")


def tail_checks():
    # Arbitrary complex transformations of rank-two links.
    def mat():
        return rng.normal(size=(3,2))+1j*rng.normal(size=(3,2))
    for j in range(250):
        x = mat()@mat().T
        u,s,v = np.linalg.svd(x)
        tail = x-s[0]*np.outer(u[:,0],v[0,:])
        left,right = mat().T,mat()
        a = np.linalg.norm(left@tail@right)
        b = np.linalg.svd(left@x@right,compute_uv=False)[1]
        assert a>=b-1e-10
    print("Single-link residual inequality: passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    exercise()
    complete_example()
    tail_checks()
