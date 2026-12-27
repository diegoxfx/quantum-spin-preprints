"""Open determinant and orientation checks for the exact branch."""
from flint import arb,arb_mat
from algebra import certify,diff
from onset import check

def verify():
 r=certify()
 m,v,y,a,t,p,q,ii,jj,kk,b0,b1,b2,b3,b4,b5,b6=r
 X,Y,P,R=(b0,b1),(b2,arb(1)),(b3,b4),(b5,b6)
 def det(V,W):return V[0]*W[1]-W[0]*V[1]
 minors=[det(X,R),det(Y,P),det(X,P),det(Y,R),det(X,R)+det(Y,P)]
 assert all(abs(z)>arb("0.003") for z in minors)
 assert not diff(r).det().contains(0)
 assert abs(ii)>4
 assert b2>0 and b5>0 and b3>0
 print('label determinants',*[x.str(12) for x in minors])
 km,kc=check(r)
 c=(m*m-1)/(m*m+1)
 assert arb(2759)/4441<c<arb(4)/5
 print('overlap at contact',c.str(35))
 print('KM, KC',km.str(25),kc.str(25))
if __name__=='__main__':
 assert __debug__
 verify()
