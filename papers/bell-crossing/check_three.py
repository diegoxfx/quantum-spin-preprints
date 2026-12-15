"""Numerical regression for gram.tex, comparing all quadratic decompositions."""
import numpy as np
rng=np.random.default_rng(373)
n=15000
def xyz():
    v=rng.standard_normal((n,3))
    return v/np.linalg.norm(v,axis=1)[:,None]*rng.uniform(.01,.999,(n,1))
def dot(x,y):
    return np.einsum('...i,...i->...',x,y)
def mat(M,x):
    return np.einsum('...ij,...j->...i',M,x)
def quad(x,M):
    return dot(x.conj(),mat(M,x)).real
def norm(x):
    return dot(x.conj(),x).real
def gram(x):
    return np.eye(3)-1j*np.cross(x[:,None,:],np.eye(3))
def test(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-9,atol=1e-8)
def ge(a,b):
    assert (a-b).min()>-1e-8,(a-b).min()
x,y,xp=xyz(),xyz(),xyz()
v=xp-x
r,s,rp=norm(x),norm(y),norm(xp)
u=rp-r
W,F,Wp=gram(x),gram(y),gram(xp)
G,H,Gp=map(np.linalg.inv,(W,F,Wp))
# Random cycle increments of equal bilinear square.
def cycle():
    M=rng.standard_normal((n,2,2))+1j*rng.standard_normal((n,2,2))
    return M
B,C,D,A,E=[cycle() for _ in range(5)]
def z(M):
    p,q,r,s=M[:,0,0],M[:,0,1],M[:,1,0],M[:,1,1]
    return np.stack([q+r,1j*(q-r),p-s],axis=1)/8
Z,U=z(A@B@C@D),z(C@D@A@B)
dZ,dU=z(E@B@C@D),z(C@D@E@B)
test(dot(Z,Z),dot(U,U))
test(dot(dZ,dZ),dot(dU,dU))
h=2*x/3-Z
hp=2*xp/3-Z-dZ
w=mat(G,h)
J0=hp-mat(Wp,w)
cross=np.cross(x,w.real)
test(quad(w,W),norm(w.imag+cross)+norm(w.real)-norm(cross))
ge(quad(w,W),(1-r)*norm(w.real))
test(quad(hp,Gp)-quad(h,G),quad(J0,Gp)+2*dot(w.conj(),hp-h).real-quad(w,Wp-W))
test(quad(x-Z,G)-r/3-dot(h,h).real/2,quad(h,G)-dot(Z,Z).real/2)
I=-np.stack([dot(x,Z).imag,dot(y,U).imag],axis=1)
Ip=-np.stack([dot(xp,Z+dZ).imag,dot(y,U+dU).imag],axis=1)
delta=Ip-I
test(delta[:,0],dot(v,J0).imag+dot(v,h).imag+dot(x,hp-h).imag)
K=quad(dU,H)-dot(dU,dU).real
ge(K,2*delta[:,1]**2/s)
# Pointwise estimates for the auxiliary martingales.
Lf, dLe, Y = rng.standard_normal((3,n))
ge(quad(J0,Gp)+K+Lf**2*norm(v)+s*dLe**2/2, -2*Lf*dot(v,J0).imag-2*dLe*delta[:,1])
test((I[:,0]+Y)**2/(1-r)+(1-r)*Lf**2-2*Lf*(I[:,0]+Y),
     ((I[:,0]+Y)/np.sqrt(1-r)-np.sqrt(1-r)*Lf)**2)
print(n,'random checks passed')
