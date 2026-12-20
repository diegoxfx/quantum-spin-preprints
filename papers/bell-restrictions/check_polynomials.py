"""Auxiliary scalar inequality. Exact arithmetic for two polynomials."""
import math
import numpy as np
from math import comb
import flint as ft
Q=ft.fmpq
C=ft.fmpq_mpoly_ctx.get(['f','u','r']);f,u,r=C.gens()
def build():
    k=Q(5,7)
    t=f*u*u
    m=1-f*u
    h=1+Q(19,40)*t-Q(1,16)*t*t
    p=1-u
    d=f*p*p
    W=m*m-2*k*f*p*m+k*k*d
    D=m*m-k*k*d
    T=2*(m-k*f*p)
    a=1-f/2
    b=1-f*u*u
    s=1-f*r*r
    j=1+f*r*r
    l=Q(1,4)+6*f*r*r
    den=m*m*h*D*T
    V=k*W*m*m*h*T
    L=W*m*h*D
    mul=((V+l*den)/(m*h))
    c0=k*(s*j*j-j*f*(s+2*r)**2)*den+s**3*V+l*(s**3+s*j*j)*den
    c1=(2+2*k)*j*den-T*s*(den/m)+s*mul*(2*m*h-8*b)+s*L*(1-a*a)+2*l*j*den
    c2=(2+k+2*l)*den+k*d*(den/(m*m))+V+(L/(m*h))*((2+2*a)*m*h-8*b)
    disc=(4*c0*c2-s*c1*c1)/f
    return c2,disc
def power(p):
    a=np.zeros(tuple(int(t)+1 for t in p.degrees()),dtype=object)
    den=math.lcm(*(int(c.q) for c in p.coeffs()))
    for e,c in p.to_dict().items():
        a[tuple(map(int,e))]=int(c*den)
    return a
def basis(n,l,h,d):
    return np.array([[d**(n-j)*sum(comb(j,a)*l**(j-a)*h**a*comb(n-j,i-a)
       for a in range(max(0,i+j-n),min(i,j)+1))
       for j in range(n+1)] for i in range(n+1)],dtype=object)
def axis(a,i,l,h,d):
    z=basis(a.shape[i]-1,l,h,d)
    return np.moveaxis(np.tensordot(z,a,axes=[1,i]),0,i)

def verify(a, half, total, boxes):
    b=axis(a,0,0,1,1)
    b=axis(b,1,half,half+1,total)
    for i in range(boxes):
        y=axis(b,2,3*i,3*(i+1),5*boxes)
        pos=int((y>0).sum())
        zeros=int((y==0).sum())
        if pos+zeros!=y.size or not pos:
            raise ArithmeticError((a.shape,half,i))
        print('degrees',tuple(n-1 for n in a.shape),'box',half,i,'positive',pos,'zero',zeros)
if __name__=='__main__':
    a,b=map(power,build())
    verify(a,0,1,1)
    verify(b,0,2,2)
    verify(b,1,2,3)
