from rootpoly import *
isocenter="""2.06898106976922 0.681327854268614 0.0586683408990991
1.59717770559241 0.560533853424022 0.678005967679010 0.624052414665700
-4.44990901220988 4.02333636375222 0.355259570922554
-0.0478279752119201 0.632574434499629 0.843026175964738 0.751724946159790
1.02949950902691 0.0437615293217988 -0.642200860718609"""
def isolate(inner):
 mid=list(map(arb,isocenter.split()))
 h=arb('1e-12')
 assert len(mid)==len(inner)==17
 assert all(abs(x-a)<h for x,a in zip(inner,mid))
 box=[arb(a,h)for a in mid]
 R=diff(mid).inv().mid()
 I=arb_mat([[int(i==j)for i in range(17)]for j in range(17)])
 K=I-R*diff(box)
 assert all(abs(x)<h/100 for x in (R*fun(mid)).entries())
 assert all(sum(abs(x)for x in row)<arb('1e-6') for row in K.tolist())
 assert not R.det().contains(0)
 assert all(box[j]>0 for j in (0,1,3,14))

def certify():
 mid=init()
 h=arb("1e-50")
 box=[arb(a,h)for a in mid]
 R=diff(mid).inv().mid(); I=arb_mat([[int(i==j)for i in range(17)]for j in range(17)])
 K=I-R*diff(box)
 assert all(abs(x)<h/4 for x in (R*fun(mid)).entries())
 assert all(sum(abs(x)for x in row)<arb(1)/2 for row in K.tolist())
 assert not R.det().contains(0)
 isolate(box)
 print('certified',box[0])
 return box
def blocks():
 for idx in [[0,1,6,7],[4,5,2,3]]:
  def f(x):
   a=[zero]*8
   for j in x:a[j]=one
   return form(a)
  d=[f([l])for l in idx]
  A=[[2*d[i]if i==j else f([idx[i],idx[j]])-d[i]-d[j]for i in range(4)]for j in range(4)]
  yield A
def upper(box):
 assert box[0]<arb('2.06898106977')
 dom=box.copy();dom[0]=arb("2.06898106977","1e-12")
 for A in blocks():
  W=arb_mat(4,4,values(eval_polys(sum(A,[])),dom))
  dW=arb_mat(4,4,values(eval_polys([a.derivative('m')for a in sum(A,[])]),dom))
  for j in range(1,4):assert arb_mat([row[:j]for row in W.tolist()[:j]]).det()>0
  der=sum(arb_mat([row if l!=j else dW.tolist()[l]for l,row in enumerate(W.tolist())]).det()for j in range(4))
  print(der)
  assert der>0

def local(box):
 # fix coordinates 3 and 7 of the two rays as gauges; Schur lower envelope
 first=form([xx[0],xx[1],zero,zero,zero,zero,xx[2],one])
 grad1=values(eval_polys([first.derivative(f0)for f0 in names[1:10]]),box)
 print('first',grad1)
 H=diff(box).tolist()
 free=[10,11,12,13,14,15]
 def sub(r,c):return arb_mat([[H[j][l] for l in c]for j in r])
 X=range(1,10)
 A=sub(X,X)-sub(X,free)*sub(free,free).inv()*sub(free,X)
 for t in range(9):
  if grad1[t].contains(0):continue
  J=arb_mat([[int(j==l)if j!=t else -grad1[l]/grad1[t]for l in range(9)if l!=t]for j in range(9)])
  H0=-(J.transpose()*A*J)
  assert all((-1)**j*H0.charpoly()[j]>0 for j in range(9))
  break
if __name__=='__main__':
 box=certify();upper(box);local(box)
