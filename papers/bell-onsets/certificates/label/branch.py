"""Orientation, probability coefficient and geometry of the diagonal branch."""
import completion as comp
from completion import *
from diagonal import controls
def trw(C,l):
    d=comp.U@C@comp.U.T
    return sum(z0[9+2*l+j]*d[j,j] for j in range(2))

B=arr([kron(u,z,h)+kron(z,sign*Z@u,h) for sign in (1,-1) for u in I]).T*n/2
E=arr([kron(u,h,z)+kron(h,sign*Z@u,z) for sign in (1,-1) for u in I]).T*n/2
ctrl=list(controls(*z0[:9]))
dM=[(y-x)*4/(3-m) for x,y in zip(ctrl[0],ctrl[1])]
D=L=Flat=Schur=box(0)
C=V.T@V
N=arr([[v,box(0)],[box(0),1/v]])
G=arr([[cx(comp.a),Cx(0,t)],[Cx(0,-t),cx((1+t*t)/comp.a)]])
T=complexify(V)+complexify(B)*Cx(p0,q0)+complexify(E)*Cx(-p0,q0)
AA=T.conj().T@kron(G,G,complexify(N))@T
assert all(z0[9+j].l>0 for j in range(4))
r=[-b/d for d,b,_ in M]
def far(x):return x.l>S//10**4 or x.h<-(S//10**4)
assert all(far(r[i]-r[j]) for i,j in ((0,1),(2,3),(0,2),(1,3)))
for l in range(2):
    setup(l)
    D+=trw(C,l)
    DM=zeros(4,4)
    for j in range(2):
        o=6*l+3*j
        x,y,w=dM[o:o+3]
        DM[2*j:2*j+2,2*j:2*j+2]=arr([[x,y],[y,w]])
    L+=trw(DM,l)
    slope=arr([ig*(2-2*(i+j))+kn*(2-2*(l+d)) for i,j,d in product(range(2),repeat=3)])
    coeff2=arr([u*(u-1)*ig*ig/2+w*(w-1)*kn*kn/2+u*w*ig*kn
                for i,j,d in product(range(2),repeat=3)
                for u,w in [(2-2*(i+j),2-2*(l+d))]])
    T1=(B-E)*jb
    mix=(V.T*slope)@T1
    Flat+=trw((V.T*coeff2)@V+mix+mix.T+T1.T@T1,l)
    H0=comp.H@center(R0)@comp.H.T
    Schur+=sum(z0[9+2*l+j]*H0[j,j] for j in range(2))
    gap=(AA*cx(N[l,l])-complexify(C))@complexify(comp.U.T)
    assert any(far(x.r) for x in gap.flat)
    assert any(far(x.i) for x in gap.flat)
alpha=L/D
cost=(Flat+Schur)/D
slope=2*cost/alpha
Km=alpha*alpha/(16*cost)
Kc=Km*(n*n/(4*m))*(n*n/(4*m))
if __name__=='__main__':
 for label,x in zip(('D','L','Flat','Schur','alpha','cost','slope','Km','Kc'),(D,L,Flat,Schur,alpha,cost,slope,Km,Kc)):
    assert x.l>0
    assert x.l%10**53 and x.l//10**53==x.h//10**53
    whole,frac=divmod(x.l//10**53,10**27)
    print(label,str(whole)+"."+str(frac).zfill(27))
