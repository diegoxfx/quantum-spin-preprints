"""Bernstein certificate for a receiver measurement confined to the qutrit.
Requires NumPy, SymPy and assertions. All sign tests are integer tests.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
import sympy as s, numpy as np
from math import comb, factorial
r=s.sqrt(2)
x,p,q=s.symbols('x p q');V=x,p,q
h=s.expand(s.radsimp(2*(3+2*r)/(6+2*r)));l=3-2*h
c=(6+2*r)/3
k=s.expand(s.radsimp(r/(h-l)**2))
t=3-p-q;v=1+x*x;w=q+x*x*p
R=c*(t*v+w)+k*((1-v/3)*(p-h)**2+(x*x-v/3)*(q-h)**2-v*(t-h)**2/3)
B=R-(1+x)**2*t-w
D=s.expand(B*B-4*(1+x)**2*t*w)
L=k*(2-x*x)/3
C=s.expand(L**2*t*w-1)
B2=s.expand(L*B-L**2*t*w-1)
D2=s.expand(B2**2-4*x*x*t*w*L**2)
# The root coordinates in the unit cube are in [j/Q, (j+1)/Q] exactly.
Q=2**40
Y=np.array([int(s.floor(Q*u)) for u in (r/2,h/3,l/3)],dtype=object)
# All coefficient arrays have common positive scale, with integer lower and upper bounds.
def init(exprs):
 # Change variables p=3y, q=3z, then convert to tensor Bernstein basis.
 polys=[s.Poly(z,*V,extension=r) for z in exprs]
 dims=np.max([z.degree_list() for z in polys],axis=0).tolist()
 A=np.zeros((len(polys),2,*[d+1 for d in dims]),dtype=object)
 for n,poly in enumerate(polys):
  for (i,j,g),f in poly.terms():
   # 80-bit rounding enclosure
   a,b=s.expand(f*3**(j+g)*2**80).as_coeff_Add()
   a=int(s.floor(a)+s.floor(b))
   A[n,:,i,j,g]=[a,a+2]
 for axis,d in enumerate(dims,2):
  F=np.array([[comb(i,j)*factorial(j)*factorial(d-j) for j in range(d+1)] for i in range(d+1)],dtype=object)
  A=np.moveaxis(F@np.moveaxis(A,axis,-2),-2,axis) if axis!=A.ndim-1 else A@F.T
 return A
def split(A,axis):
 # Midpoint subdivision scaled by 2**d.
 d=A.shape[axis]-1
 F=np.array([[comb(i,j)*2**(d-i) for j in range(d+1)] for i in range(d+1)],dtype=object)
 Z=np.moveaxis(A,axis,-1)
 return [np.moveaxis(Z@G.T,-1,axis) for G in [F,F[::-1,::-1]]]
def psd(A):
 # Sylvester criterion on every coefficient matrix in the common Bernstein basis.
 l,u=A[:,0],A[:,1]
 a,d,g=l[:3];b,e,f=np.maximum(abs(l[3:]),abs(u[3:]))
 if min(a.min(),d.min(),g.min())<=0:return False
 if (a*d-b*b).min()<=0:return False
 # It suffices to prove positivity for the lower diagonal entries.
 # handle mixed signs
 h=np.minimum.reduce([i*j*m for i in (l[3],u[3]) for j in (l[4],u[4]) for m in (l[5],u[5])])
 return (a*d*g+2*h-a*f*f-d*e*e-g*b*b).min()>0
def verify(A,mode):
 S=[(A,0,Y)];n=0;mm=0
 while S:
  a,m,y=S.pop();n+=1;mm=max(mm,m)
  if mode==1:
   if a[0,0].min()>=0 or (m>=6 and y.min()>=0 and y.max()+2**((m+2)//3)<=Q and psd(a[1:])):continue
  else:
   if a[0,1].max()<=0 or (a[1,0].min()>=0 and a[2,0].min()>=0):continue
  if m>54:raise ArithmeticError((m,n))
  for i,b in enumerate(split(a,2+m%3)):
   yy=y.copy();yy[m%3]=2*y[m%3]-i*Q;S.append((b,m+1,yy))
 assert (n,mm)==[(161,20),(75,11)][mode-1]
 print('PASS',mode,'nodes',n,'depth',mm)
z={x:r/2,p:h,q:l}
assert all(s.expand(f.subs(z))==0 for f in [D,*[D.diff(y) for y in V]])
verify(init([D,D.diff(x,2),D.diff(p,2),D.diff(q,2),D.diff(x,p),D.diff(x,q),D.diff(p,q)]),1)
verify(init([C,B2,D2]),2)
