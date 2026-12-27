"""Verify the polynomial for all weights at least two thirds."""
from math import comb
import numpy as np, flint as ft
Q=ft.fmpq
C=ft.fmpq_mpoly_ctx.get(['s','u','t'])
s,u,t=C.gens()
f=1-s*s
def build():
 k=Q(4,9);t0=Q(2,3)
 x=f*u*u;m=1-f*u;b=(1-x)*(1+x/4);h=1+3*x/4
 d=f*(1-u)**2
 w=m*m-2*k*f*(1-u)*m+k*k*d
 D=s
 T=m-k*f*(1-u)
 tp=t+t0;p=tp*h;q=m*p;H=b+q;L=2*b*b*(1+tp)**2-H*H-p**2*(1-f)*x
 A=2*q*H+k*(H*H+p*p*d-f*b*b)-p*H*T
 E=A*H*T-(k*L*D*H*T+p*L*w)
 G=2*(1+k)*q-k*f*b
 U=G;delta=4*k*k*f*b*b
 Z=2*G**2-delta
 return (E*Z-delta*U*b*H*T)/(1-s)
def power(p):
 import math
 a=np.zeros(tuple(int(t)+1 for t in p.degrees()),dtype=object)
 den=math.lcm(*(int(c.q) for c in p.coeffs()))
 for e,c in p.to_dict().items():a[tuple(map(int,e))]=int(c*den)
 return a
def basis(n,l,h,d):
 return np.array([[d**(n-j)*sum(comb(j,a)*l**(j-a)*h**a*comb(n-j,i-a) for a in range(max(0,i+j-n),min(i,j)+1)) for j in range(n+1)] for i in range(n+1)],dtype=object)
def axis(a,i,l,h,d):
 z=basis(a.shape[i]-1,l,h,d)
 return np.moveaxis(np.tensordot(z,a,axes=[1,i]),0,i)
def contrast(P):
 k=Q(4,9)
 for S in (Q(1,7),Q(5,8),Q(999,1000)):
  for U in (Q(2,11),Q(3,5),Q(98,100)):
   for p in (Q(2,3),Q(1),Q(5),Q(180)):
    F=1-S*S
    m=1-F*U
    x=F*U*U
    b=(1-x)*(1+x/4)
    h=1+3*x/4
    g=F*(1-U)/m;d=F*(1-U)**2/(m*m)
    W=1-2*k*g+k*k*d
    q=p*m*h/b
    xi=(1+q)*(1-k*g)
    eps=(1-F)*x/(m*m)
    L=2*(1+p)**2-(1+q)**2-q*q*eps
    P1=2*q*(1+q)+k*((1+q)**2+q*q*d-F-L*S)-q*(xi+L*W/xi)
    A=2*(1+k)*q-k*F
    G=A*b
    den=b**2*(b*(1+q))*((1-k*g)*m)
    assert (1-S)*P(S,U,p-Q(2,3))==(P1-4*k*k*F*A/(2*A*A-4*k*k*F))*den*(2*G*G-4*k*k*F*b*b)
if __name__=='__main__':
 p=build();contrast(p);a=power(p)
 assert a.shape==(28,22,6)
 b=axis(a,0,0,1,1)
 for l,h,z in [(0,2,0),(2,5,192)]:
  v=axis(b,1,l,h,5)
  assert (v>=0).all()
  assert (v==0).sum()==z
  print('OK',l,h,a.shape,(v>0).sum(),(v==0).sum())
