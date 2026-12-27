"""Certified curvature upper bound at the algebraic solution."""
from itertools import product
from flint import arb,acb,acb_mat
from algebra import certify
from higher import kp,tr,colpack,dagger,gram,real,coeffs,pos

def eye(n):
 return acb_mat([[int(i==j) for j in range(n)]for i in range(n)])

def check(s):
 m,v,y,a,t,p,q,ii,jj,kk=s[:10]
 n=1+m*m; r=n.sqrt()
 h,z,f,g=[acb_mat([[x/r],[y0/r]]) for x,y0 in ((m,1),(m,-1),(1,-m),(-1,-m))]
 I=eye(2); Z=acb_mat([[1,0],[0,-1]])
 V=colpack([n*(tr(x,z,f)+tr(h,sign*Z*x,g)) for sign in (1,-1)
            for x in (acb_mat([[1],[0]]),acb_mat([[0],[1]]))])
 C=dagger(V)*V
 W=[];B=[];E=[]
 for i,j,l in product(range(3),range(3),range(4)):
  if (i==0)!=(l==0) or (j==0)!=(l==2):continue
  a0,c0=[h,f,h][i],[z,g,z][j]
  W.append(tr(a0,c0,[h,f,z,g][l]))
  D=[tr(-f,c0,h),tr(a0,c0,h),tr(a0,-g,z),tr(a0,c0,z)][l]
  B.append(D if l<2 else D*0)
  E.append(D if l>1 else D*0)
 W,B,E=map(colpack,(W,B,E))
 W1=W+acb(p,q)*B+acb(-p,q)*E
 X=acb_mat([[x]for x in s[10:12]+[0,0,0,0,s[12],1]])
 Y=acb_mat([[x]for x in [0,0]+s[13:]+[0,0]])
 def price(M):
  return ((dagger(X)*M*X)[0,0]+(dagger(Y)*M*Y)[0,0]).real
 norm=price(kp(I,C))
 assert norm>0
 assert not (s[10]*s[16]-s[11]*s[15]).contains(0)
 assert not (s[12]*s[14]-s[13]).contains(0)
 assert not (s[10]-s[11]*s[12]).contains(0)

 # T includes unnormalized sector columns. The trace factor is norm.
 T=kp(I,dagger(W)*V)/arb(2).sqrt()
 H=dagger(T)
 def cmp(A):return H*A*T
 L=kp(I,W)
 Yb=kp(I,B-E)
 N=gram(v,y); G=gram(a,t)
 A=kp(N,dagger(W1)*tr(G,G,N)*W1)
 Qa=(A+A.conjugate())/4
 Qf=dagger(L)*L/2
 R0=eye(24)-Qf
 Tplus=T*kp(I,C.inv())*H
 assert all(v.contains(0) for v in (H*T-kp(I,C)).entries())
 assert all(v.contains(0) for v in (R0*T).entries())
 inv=(R0+Tplus).inv()-Tplus
 Lg=kp(I,tr(Z,I,I)+tr(I,Z,I))
 Ln=kp(Z,eye(8))+kp(I,tr(I,I,Z))
 Qg=dagger(L)*Lg*L/2
 Qb=(dagger(Yb)*L+dagger(L)*Yb)/2
 Qn=dagger(L)*Ln*L/2
 ds=[cmp(q0)for q0 in (Qg,Qb,Qn)]
 jac=acb_mat([[(dagger(X)*d*e*X+dagger(Y)*d*e*Y)[0,0]for e in ds]for d in ds])
 assert all(x>0 for x in pos(real(jac)))
 assert all(price(d).contains(0)for d in ds)
 # The imaginary tangent and the unequal weighting of conjugate successes
 imag=acb(0,1); sy=acb_mat([[0,imag],[-imag,0]])
 U=kp(I,B)*imag
 full=[dagger(L)*kp(I,tr(sy,I,I)+tr(I,sy,I))*L/2,
       dagger(L)*(kp(sy,eye(8))+kp(I,tr(I,I,sy)))*L/2,
       (dagger(L)*U+dagger(U)*L)/2,(A-A.conjugate())/4]
 ids=list(map(cmp,full))
 mat=acb_mat([[(dagger(X)*d*e*X+dagger(Y)*d*e*Y)[0,0]for e in ids]for d in ids])
 assert all(x>0 for x in pos(real(mat)))
 assert t>arb("0.56") and y>arb("0.058")
 assert G[0,0].real>G[1,1].real and N[0,0].real<N[1,1].real
 d13=(dagger(f+acb(p,q)*h)*N*(g+acb(-p,q)*z))[0,0]
 assert d13.real<arb("-0.10") and d13.imag>arb("1.19")
 print("D cross",d13.str(18))
 dQ=ii*Qg+jj*Qb+kk*Qn
 R1=Qf-Qa-dQ
 M0,N1,*_=coeffs(s,m,arb(3))
 dM=(N1-M0)*4/(3-m)
 assert all(x>0 for x in pos(dM-real(eye(8))*64))
 assert all(x>0 for x in pos(real(eye(4))*576-real(C)))
 assert all(v.contains(0) for v in (cmp(R1)-acb_mat(M0.tolist())).entries())
 alpha=price(acb_mat(dM.tolist()))/norm
 K=ii*Lg+kk*Ln
 L1=jj*Yb
 Q2=(dagger(L)*K*K*L/2+dagger(L1)*K*L+dagger(L)*K*L1+dagger(L1)*L1)/2
 B0=price(cmp(Q2))/norm
 S=price(cmp(R1*inv*R1))/norm
 assert alpha>0 and S>0 and B0>0
 u=alpha/(2*(B0+S))
 C_m=alpha*u/8
 fac=n*n/(4*m)
 C_c=C_m*fac**2
 for name,x in [('norm',norm),('alpha',alpha),('Cflat',B0),('Schur',S),('optimal slope',u),
                ('bound_m',C_m),('bound_c',C_c),('without Schur',alpha**2/(16*B0))]:
  print(name,x.str(22))
 assert arb('0.00413928565318957')<C_m<arb('0.00413928565318958')
 assert arb('0.04699510907708719')<C_c<arb('0.04699510907708721')
 return C_m,C_c
if __name__=='__main__':
 assert __debug__
 check(certify())
