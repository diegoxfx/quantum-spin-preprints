"""Equality and minimal Hessian check on the real-label domain."""
from diag_contact import *
from rigidity import span

def check_span():
 g=list(groups())
 for q in [u*z[0]*a for a in [t,t*t,x,y,y*t,y*y,gam*v]]+[u*gam*a for a in z[1:]]:
  j={ch.parity(k)for k in q.to_dict()}
  assert len(j)==1
  span(q,g[4+j.pop()])
 # Test the coefficient of u^4 at v=0.
 r=root(); c=contact(r)
 assert 0<c[1]<arb('0.7') and c[3]>0 and 1-c[1]**2-c[3]**2>0
 assert r[0]>2 and c[4]>0
 X,Y,P,Q=rays(r)
 assert X<0<Y and P<0<Q
 for p in [(r[0],0,0,0,1,0,0,0,1,0,0,0,0),c]:
  d=0
  for coeff,vec in zip(labels(r),targets()):
   d+=coeff*sum(int(w0)*mv(p,k[:4]+(0,)+k[5:])for k,w0 in vec.to_dict().items()if k[4]==4)
  assert d>0
  print('u^4 coefficient',d.str(12))
 print('Odd-sector membership and isolated u coordinate verified.')
if __name__=='__main__':
 assert __debug__
 check_span()
