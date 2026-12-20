"""Exact expansions for the scalar inequality. Requires SymPy."""
import sympy as sy

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

def check(name, value):
    val = sy.cancel(value)
    assert val == 0, (name,val)
    print("OK",name,flush=True)

A,B,r,x,y,m,n,p = sy.symbols("A B r x y m n p",real=True)
t=1-r
S=A+B
L=(1+A)*(1+B)
P=L-1
D=P+2*r-r*r
omega=r*(1+A)*(B+r)/D
# For the first disk use X=s a (w+i j).
# At Y=0 the contribution of Y to C is rB/4.
w,j=sy.symbols("w j",real=True)
K0=A*B*((r*w+sy.Rational(1,2)-r)**2+r**2*j**2)
C0=r*A*((w-sy.Rational(1,2))**2+j**2)+r*B/4+(1+t)**2/4
h0=t*(r*A*(w*w+j*j)/(1+A)+t)
q2=r*B*((A*(r*w+sy.Rational(1,2)-r)+P/2)**2+(A*r*j)**2)
Ureal=2*r*A*w-r*(1+A)
Uimag=2*r*A*j
target=P*D/(4*r*(1+A)*(P+r))*(2*t*omega*(t*A/2+Ureal)-Ureal**2-Uimag**2)
check("quadratic coefficient",r*A-P*(1-t/(1+B))+B*(P+r)/(1+B))
check("disk bound",K0-P*(C0-h0)+(1+B)*q2/(B*(P+r))-target)
check("radius",A+omega-(A+r)*(P+r)/D)
check("maximum",P*D/(4*r*(1+A)*(P+r))*t*t*omega*(A+omega)
      -t*t*P*(A+r)*(B+r)/(4*D))
Z=P*(S+r)-A*B*(2-r)
check("p0",P*(A+r)*(B+r)-A*B*D-r*Z)
check("x", (P+r)*S*(A+r)-r*Z-A*(A*A*B+A*A+A*B*B+2*A*B+A*r+B*B+B*r*(3-2*r)))
check("p1",S*D*(S+r)-Z*(S+r*(1+t))-A*B*(S+2*r)*(2-r)*(1-r))
check("p2",(S+2*r)*(S+r*(1+t))-r*(S+r)*(S+2*(1+t))-t*S*S)

# Re(Z_X), Re(Z_Y) and imaginary parts m,n.
U=x+t*A/2
V=y+t*B/2
def gram(z,a,imag):
    return ((z+r+(2*r-1)*a)**2+imag**2)/a+4*r*t*(1+a)
F=(x-t*p/2)*gram(V,B,n)+(y-t*p/2)*gram(U,A,m)-4*r*U*V
F+=(A+r-U)*(B+r-V)-m*n-r*((A+r)*(B+r)-t*t*(A+p)*(B+p))
u2=(x-t*A/2)**2+m*m
v2=(y-t*B/2)**2+n*n
uv=(x-t*A/2)*(y-t*B/2)-m*n
T=(y-t*p/2)*u2/A+(x-t*p/2)*v2/B+uv
T+=2*r*(1/A+1/B)*x*y-t*p*r*(x/A+y/B)
T+=r*(2-r-t*p)*(x+y)+r*r*((y-t*p/2)/A+(x-t*p/2)/B)
T+=t*r*((A+B)*(1-p)/2+r-(2+t)*p+t*p*p)
check("final expansion",F-T)

# Separate check of 4r M squared in variables X=sa(w+i j), Y=sb(l+i k).
l,k=sy.symbols("l k", real=True)
V2=A*B*((r*((w-1)*(l-1)-j*k)-sy.Rational(1,2))**2 +r*r*((w-1)*k+(l-1)*j)**2)
C=C0-r*B/4+r*B*((l-sy.Rational(1,2))**2+k*k)
ZX=t*A+Ureal
ZY=t*B+2*r*B*l-r*(1+B)
M1=1+r*A*((w-1)**2+j**2)
M2=1+r*B*((l-1)**2+k**2)
check("M",4*r*(V2+C)-4*r*M1*M2-r*(A+r)*(B+r)+(A+r-ZX)*(B+r-ZY)-Uimag*(2*r*B*k))
