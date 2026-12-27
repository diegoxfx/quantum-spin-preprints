"""Directed interval checks for the branch with a real outer metric."""
from itertools import product
from flint import arb,acb_mat,ctx
from higher import tr,colpack,dagger
from onset import eye

def check():
 ctx.prec=300
 a=(1+arb(17).sqrt())/2
 m=(a+(a*a-4).sqrt())/2
 n=1+m*m; r=n.sqrt()
 h,z,f,g=[acb_mat([[x/r],[y/r]]) for x,y in ((m,1),(m,-1),(1,-m),(-1,-m))]
 I=eye(2); Z=acb_mat([[1,0],[0,-1]])
 V=colpack([n*(tr(x,z,f)+tr(h,sg*Z*x,g)) for sg in (1,-1)
            for x in (acb_mat([[1],[0]]),acb_mat([[0],[1]]))])
 C=dagger(V)*V
 W=[];U=[]
 for i,j,k in product(range(3),range(3),range(4)):
  if (i==0)!=(k==0) or (j==0)!=(k==2):continue
  A,B=[h,f,h][i],[z,g,z][j]
  W.append(tr(A,B,[h,f,z,g][k]))
  U.append([tr(-f,B,h),tr(A,B,h),tr(A,g,z),tr(A,B,-z)][k])
 W,U=map(colpack,(W,U))
 J=dagger(W)*V/arb(2).sqrt()
 R=eye(12)-dagger(W)*W/2
 P=J*C.inv()*dagger(J)
 Rplus=(R+P).inv()-P
 L=tr(Z,I,I)+tr(I,Z,I)
 Dg=dagger(V)*L*V
 Q1=(dagger(W)*U+dagger(U)*W-dagger(W)*L*W)/2
 Q2=(dagger(U)*U-dagger(U)*L*W-dagger(W)*L*U+dagger(W)*L*L*W/2)/2
 x=acb_mat([[2-m],[1],[0],[0]])
 y=acb_mat([[0],[0],[m],[2*m-1]])
 def val0(r,T):return (dagger(r)*T*r)[0,0].real
 g1=val0(x,Dg);g2=val0(y,Dg)
 assert g1<0 and g2>0
 lam=-g1/g2
 eta=-arb(9)*val0(x,C)/(10*lam*val0(y,C))
 assert abs(eta)<1
 def val(T):return val0(x,T)+lam*val0(y,T)
 den=val(C)
 assert den>0
 alpha=8*(m*(m-2)+lam*(2*m-1))*(4*m**3-3*m**2-4*m-1)/den
 B=val(dagger(J)*Q2*J)/den
 S=val(dagger(J)*Q1*Rplus*Q1*J)/den
 assert alpha>0 and B>0 and S>0
 slope=alpha/(2*(B+S))
 Cm=alpha*slope/8
 Cc=Cm*(n*n/(4*m))**2
 assert arb('0.0574232504061302541151608828416')<Cc<arb('0.0574232504061302541151608828418')
 print('verified coefficient for the real branch')
 for name,H in [('m',m),('c',1-2/n),('lambda',lam),('eta',eta),('alpha',alpha),('B',B),('S',S),
                ('dt/dm',slope),('gain in m',Cm),('gain in c',Cc)]:
  print(name,H.str(30))
if __name__=='__main__':
 assert __debug__
 check()
