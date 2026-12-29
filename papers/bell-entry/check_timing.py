"""Verify the post-announcement bound on every early answer table exactly."""
import sympy as sp
from itertools import product
i=sp.I
E=sp.eye(2)
F=(E,sp.Matrix([[0,i],[i,0]]),sp.Matrix([[0,1],[-1,0]]),sp.diag(i,-i))
def q(x):return sum((x[j]*F[j] for j in range(4)),sp.zeros(2))
def pair(s,t):
 d=sp.diag(*s)
 u=d*t
 h=sp.zeros(4)
 g=sp.zeros(4)
 if abs(sum(u)) in [4,0]:
  for j in range(4):
   S=[k for k in range(4) if u[k]==u[j] and k!=j]
   for k in S:
    h[k,j]=u[j]/len(S)
  g=-h
 else:
  b=sum(u)/2
  l=list(u).index(-b)
  for j in range(4):
   for k in range(4):
    if j==k:continue
    if l in (j,k):
     h[k,j]=g[k,j]=-b/3
    else:
     h[k,j]=2*b/3
     g[k,j]=-2*b/3
 h=d*h*d
 g=d*g*d
 assert h*s==t and g*t==-s and (h+g).is_symmetric()
 return h,g
def test():
 for w in product([-1,1],repeat=8):
  s,t=sp.Matrix(w[:4]),sp.Matrix(w[4:])
  h,g=pair(s,t)
  total=sp.zeros(4)
  for A,fac in ((h,s),(g,i*t)):
   for j in range(4):
    V=fac[j]*F[j]
    W=(E-i*q(A[:,j])*F[j].H).expand()
    assert W.H==W and W.trace()==2 and W.det()>=0
    Vcol=E.col_join(V.H)
    Y=(Vcol*W*Vcol.H/8).expand()
    P=(Vcol*Vcol.H/2).expand()
    assert (P*Y-Y).expand()==sp.zeros(4) and Y.trace()==sp.Rational(1,2)
    total+=Y
  assert total.expand()==sp.eye(4)
 print('256 sign tables and 2048 positive supported summands verified.')
if __name__=='__main__':test()
