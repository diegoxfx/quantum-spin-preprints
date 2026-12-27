from certified import *
from fractions import Fraction
import json,functools
BANDS=[
 ('flat',False,'new-1.0_0.07'),
 ('plain',False,'new0.07_0.1'),
 ('cross',False,'cc0.1_0.13'),
 ('atom',False,'new0.13_0.22'),
 ('plain',False,'new0.22_0.4'),
 ('plain',False,'new0.4_0.65'),
 ('plain',False,'new0.65_0.85'),
 ('cross',True,'cc-0.88_-0.85'),
 ('plain',True,'top-0.8935_-0.88'),
 ('plain',False,'new0.8935_0.9'),
 ('plain',True,'top-0.95_-0.9'),
 ('plain',True,'top-0.985_-0.95'),
 ('last',True,'real-1.0_-0.985')]
ROOT=Path(__file__).resolve().parent
def interval(name):
 a,b=name.lstrip('newtopdclasr').split('_')
 A=Fraction(a)*100000;B=Fraction(b)*100000
 assert A.denominator==B.denominator==1
 return int(A),int(B)
def load(name):return list(map(int,(ROOT/(name+'.txt')).read_text().split()))
def matrices(base,x):
 off0=0
 for G,H,B in base:
  n=len(H)
  assert len(H)==B.shape[1]
  Y=arb_mat([[R(x[off0+off(max(i,j))+min(i,j)])/10**45+R(0,'1e-30')for i in range(n)]for j in range(n)])
  W=arb_mat(B.tolist())
  off0+=off(n)
  yield W*Y*W.transpose()
 assert off0==len(x)
@functools.lru_cache(None)
def basis0(mode,rev):
 m,a,b,samp,flat0,atom=pts(refine(),rev)
 return extbase(m,a,b,samp,flat0,atom,mode,rev)
def enclosures(name):
 """Uncompressed Gram matrices as 24 arb_mat instances, in uncenter.cbases order."""
 mode,rev,name=next(v for v in BANDS if v[2]==name)
 return list(matrices(basis0(mode,rev),load(name)))
pivots.update(json.loads((ROOT/'pivots.json').read_text()))
def verify():
 # Coverage refers to the original coordinate, so negate reflected endpoints.
 assert __debug__
 end=-100000
 for mode,rev,name in BANDS:
  l,r=interval(name)
  if rev:l,r=-r,-l
  assert end==l<r
  end=r
 assert end==100000
 for mode,rev in dict.fromkeys((mode,rev)for mode,rev,name in BANDS):
  q=prepare(mode,rev)
  verify_inv(q)
  for j,k,name in BANDS:
   if (j,k)!=(mode,rev):continue
   l,r=interval(name)
   verify_gram(q,l,r,load(name))
  del q
if __name__=='__main__':verify()
