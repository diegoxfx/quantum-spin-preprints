"""Generate exact coefficients for the quartic certificate in an empty directory."""
from math import lcm
from flint import fmpq_mpoly_ctx,fmpq
ctx=fmpq_mpoly_ctx.get(['v','e','o','j','x','z','p','rho'])
v,e,o,j,x,z,p,rho=ctx.gens()
zero=0*v;one=zero+1;f=v*v;aa=1-f
class M:
 def __init__(s,a,b,c,d):s.a,s.b,s.c,s.d=a+zero,b+zero,c+zero,d+zero
 def __add__(s,t):
  if not isinstance(t,M):t=M(t,0,0,t)
  return M(s.a+t.a,s.b+t.b,s.c+t.c,s.d+t.d)
 __radd__=__add__
 def __neg__(s):return M(-s.a,-s.b,-s.c,-s.d)
 def __sub__(s,t):return s+(-t)
 def __rsub__(s,t):return t+(-s)
 def __mul__(s,t):return M(s.a*t,s.b*t,s.c*t,s.d*t)
 __rmul__=__mul__
 def __truediv__(s,t):return s*(one/t)
 def __matmul__(s,t):return M(s.a*t.a+s.b*t.c,s.a*t.b+s.b*t.d,s.c*t.a+s.d*t.c,s.c*t.b+s.d*t.d)
 def h(s):return M(s.a,s.c,s.b,s.d)
 def tr(s):return (s.a+s.d)/2
 def det(s):return s.a*s.d-s.b*s.c
 def adj(s):return M(s.d,-s.b,-s.c,s.a)
 def __repr__(s):return repr([len(s.a),len(s.b),len(s.c),len(s.d)])
I=M(1,0,0,1);N=M(1,0,0,-1);X=M(0,o,o,0);S=X@N;Y=N+S
D=I+v*N;D0=I-v*N;J=(I+N*e+X)*j;P=I-J
T=I+Y*v
ell=fmpq(7,8)
M0=I*p-N*(p*v*x)-M(0,z*p*p,z,0)*v
l=1-f*x;b=x-6*(x*x+z*z)/5;d=f*b;gamma=1-f/2
C=(M0@M0*aa+D@M0@M0@D)/2
L=(M0@(D+v*gamma*S))*(l/2+d)+(D@M0)*(l/2)
Lt=((D-v*gamma*S)@M0)*(l/2+d)+(M0@D)*(l/2)
yy=Y@J
V=J*(1-o*o)-yy@yy
H=M((1+v)*V.a,aa*V.b,aa*V.c,(1-v)*V.d)
Cw=I
H=Cw@H@Cw
G=D-H*(ell**2*f)
r=rho
O=M(0,0,0,0)
R1=Cw@Y@P*(ell*v)
R2=P@yy@Cw*(ell*v)
Q=I*(2*r)
blocks=[
 [C,L,M0,D@M0,O],
 [Lt*aa,G*(l*l),-D@R1*l,(D+R1*aa)*l,D*l],
 [J@M0*aa,-R2@D*l,P*(-2),O,Q],
 [J@M0@D*aa,(J@D+R2*aa)*l,O,(I-P*aa)*2,-Q],
 [O,J@D*l,Q,-Q,I*2]]
mat=[]
for row in blocks:
 mat.append([c for t in row for c in (t.a,t.b)])
 mat.append([c for t in row for c in (t.c,t.d)])
def det(rows,cols):
 rows=tuple(rows);cols=tuple(cols)
 d={0:one}
 for i in rows:
  e={}
  for mask,x in d.items():
   for k,c in enumerate(cols):
    if mask>>k&1:continue
    if not mat[i][c]:continue
    b=mask|(1<<k)
    y=x*mat[i][c]
    e[b]=e.get(b,zero)+(-y if (mask>>k).bit_count()%2 else y)
  d=e
 return d[(1<<len(cols))-1]
def minors():
 d=zero
 for i in range(2):
  for j in range(2):
   yield (6+i,8+j),(6+j,8+i)
 yield (6,7),(6,7)
 yield (8,9),(8,9)
def total():
 d=zero
 for rows,cols in minors():
  k=det(rows+(4,5,0,1,2,3),cols+(4,5,0,1,2,3))
  print(rows,cols,len(k),k.degrees(),flush=True)
  d+=k
 print('total',len(d),d.degrees(),flush=True)
 return d

def stage(d):
    c=[{} for _ in range(3)]
    for key,b in d.items():
        i,E,O,J,X,Z,P,t=key
        n=P-4
        if b!=d[(i,E,O,J,X,Z,8-P,t)]:
            raise ArithmeticError("Angular symmetry")
        if i<2 or abs(n)>2 or not O%2==Z%2==n%2:
            raise ArithmeticError("Parity or degree")
        if n<0:
            continue
        c[n][(i-2,E,O//2,J,X,Z//2,0,t)]=b
    for n,coeff in enumerate(c):
        a=ctx.from_dict(coeff)
        q=a.compose(v,e*o,o*o*(1-e*e),j,z*x,z*z*x*(1-x),p,rho)
        if n==1:
            q*=o*z
        print(n,q.degrees(),len(q),flush=True)
        den=lcm(*(int(c.q) for c in q.coeffs()))
        with open('dual'+str(n)+'.txt','x',encoding='ascii') as f:
            print(den,len(q),*q.degrees()[:6],file=f)
            for key,b in q.terms():
                if key[6] or (b*den).q!=1:
                    raise ArithmeticError("Integer conversion")
                print(*key[:6],key[7],int(b*den),file=f)


if __name__=='__main__':
    stage({tuple(map(int,k)):b for k,b in total().terms()})
