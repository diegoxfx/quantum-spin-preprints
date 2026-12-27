from flint import fmpq_mpoly_ctx,fmpq as Q
if not __debug__: raise RuntimeError('do not use -O')
ctx=fmpq_mpoly_ctx.get(('v','r','z','t','x'))
v,rho,z,T,x=ctx.gens()
def minors(b,damp):
 R=1-rho;X=rho*z;Y=rho-X
 k=1/(1+b);c=2*k-1;s2=4*b*k*k
 e=s2*s2/4;r=1+e;gd=(2+e)/4/r**2
 d=1+c*c*s2*gd;w0=c*gd/d;w=s2*w0
 ze=c+2*c*w-c**3*s2/2/r**3/d
 A=k*(1+b*v);J=A*A-s2*v*X
 H=(1+ze)/2*v**2+(1-ze)/2+s2*v*rho
 om=(1-v)/2
 B=r*(1+v)/2+c*(1-e)*(1-v)/2
 G=v*R+2*(B**2-r*r*v*R)/((2+e)*(1-e)*r**2)
 D0=v+s2*(1-v); U=T*(2-T)*R; h=v*U; L=v*D0-h
 C=H*A**4/d
 E=C*(J*D0**2-s2*R*v*(D0-U)**2/2)
 M=C*(J*D0*c-s2*R*L*c/2)
 N=C*J*D0
 D=C*(-om*J*D0-R*c*A*L/2)
 MM=C*((J*(c*c*X+Y+R/2)-v*R*s2*c*c*X/2)*D0-J*R*s2*U/2)
 MD=C*(-om*J-v*R*c*A/2)*c*D0
 ND=C*om*J*D0
 DD=C*(J*om**2*D0+R*(L*J-v*v*c*c*X*D0)/2)
 # P and constant
 V=2*T*J*R*w0*A**4*D0
 E=x*(E+V*s2*v*D0-2*T*(1+w)*R**2*v**2*A**4*D0**2)+T*T*R**2*v**2*A**4*D0**2*((1-w)*x+1+w)**2/4
 M+=V*s2*v*k;N+=V*s2*v*k
 D+=V*s2*v*v/2
 MM+=V*s2*v*k*k*(rho+R/2)
 MD+=V*k*s2*v*v/2;ND-=V*k*s2*v*v/2
 DD+=V*(s2*v/4+k*k*R/2)*v*v
 # W
 U=J*H*w*R*T*R**damp*D0
 E-=U*v*G*c*T*x*x*R**damp*D0
 U*=2*k*A**2
 a=U*x*(1-w)/(1+w)
 MM+=a*k*k;MD+=a*k*v/2;ND-=a*k*v/2;DD+=a*v*v*rho/4
 a=U*x*v
 E+=a*x*D0;M-=a*b*k;N+=a*b*k;D-=a/2
 MM+=a*b*b*k*k*rho;MD+=a*b*k/2;ND+=a*b*k/2;DD+=a/4
 a=-U*b*v
 E+=a*x*D0;M+=a*k;N+=a*k;D+=a*v/2
 MM+=a*k*k*rho;MD+=a*k*v/2;ND-=a*k*v/2;DD+=a*v*v/4
 a=-U*b*v*v*(1+w)/(1-w)
 MM+=a*b*b*k*k;MD+=a*b*k/2;ND+=a*b*k/2;DD+=a*rho/4

 det2=MM*DD-X*MD**2-Y*ND**2
 det3=E*det2-x*D0*(DD*(X*M*M+Y*N*N)+MM*D*D-2*D*(X*M*MD-Y*N*ND))

 return MM,det2,det3,A**4*J*R**2*v

def check():
 # w < 1/9 follows already from s^2 <= 64/289 and w <= s^2/2.
 # One positive definite sample per box is enough because det > 0 throughout its interior.
 count=0
 for mode,damp in [(0,1),(1,1),(1,0),(2,1),(2,0)]:
  mm,det2,det3,_=minors(Q(1,32),damp)
  for u in [[Q(1,2),2],[8],[40]][mode]:
   for t in [Q(1,2),Q(17,16)]:
    xs=[Q(1,2),Q(9,8)] if not mode else [Q(1,4)] if damp else [Q(3,4),Q(9,8)] if mode==1 else [Q(7,8)]
    for a in xs:
     for P in [mm,det2,det3]:assert P(u,Q(1,2),Q(1,2),t,a)>0
     count+=1
 print('positive definite samples',count)
if __name__=='__main__':check()
