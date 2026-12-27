"""Polynomial membership tests for the equality cases."""
from flint import fmpz_mat,arb
from transport import groups
from cholesky import m,x,y,t,u,v,w,z,gam,parity
from higher import difference
def span(Q,G):
 # A rational linear combination of G and its first two multiples by m.
 # It suffices to represent m*Q since m is positive.
 V=[m**j*p for j in range(3)for p in G]+[m*Q]
 A=[p.to_dict() for p in V]
 E=sorted(set(k for p in A for k in p))
 X=[[p.get(e,0) for e in E]for p in A]
 assert fmpz_mat(X).rank()==fmpz_mat(X[:-1]).rank()
def verify(s):
 facts=[
 (0,1,[u*z[0],u*t*z[0],u*x*z[0],u*y*z[0],u*y*y*z[0],u*gam*z[0],
      u*gam*v*z[0],u*gam*w*z[0]]+[u*gam*z[j] for j in range(1,5)]),
 (0,0,[gam*z[0],gam*z[0]*u*u]),(1,1,[u*z[0],u*t*z[0]])]
 for a,b,Q in facts:
  for q in Q:
   J=set(parity(k)for k in q.to_dict());assert len(J)==1
   span(q,groups(0)[8*a+4*b+J.pop()])
 assert not s[4].contains(0)
 info=s[:];info[7:10]=[0,0,0]
 A=difference(info,info[0]);assert A[0,0] < -14
 print('Membership proved. Nonflat slack at index 0:',A[0,0].str(12))
if __name__=='__main__':
 from algebra import certify
 verify(certify())
