"""Upper rank of the coefficient space, certified by polynomial null vectors."""
from transport import *
def bound():
 c=0
 # the unadjusted form differs from the adjusted form by a scalar multiple
 # of gamma^2 u^2 z0^2, already a square among the uncentered groups
 groups0=groups(c)
 g=groups0[4]
 assert gam*ch.u*z[0]==g[6]-g[8]-g[4]+g[5]
 K,den,free=kernel(c)
 assert den==fmpz_poly([0,0,0,32])
 assert len(K)==4099 and len(free)==3048 and len(set(free))==3048
 for j in free:assert K[j]=={j:den}
 verify(c,(K,den,free))
 print('rank at most 1051 for every positive m')
if __name__=='__main__':bound()
