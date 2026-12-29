"""Rational bound using the temporal concurrence correction."""
from fractions import Fraction as Q
from math import comb
import sympy as s
b,l,t,e,a,d,H = map(Q, ('.7394','1.2555','.021','.09','.0106','.117','.088725'))
k=t*(1+e)
j=b-Q(1,2)
assert t*(3+4/e)<=1 and e*d<=a
# Absorb the asymmetric part. Worst affine norm on the interval and disk.
r=Q(3,5)
for x in (0,1):
    for y in (-Q(1,2),Q(1,2)):
        A=-2*j*x+4*j*y-d
        B=2*(y+j*x)
        assert A*A/(2*j)+B*B<=3
assert k*3/d<=r
assert r+3*t+t*b/(2*j) < 1 and 2*j<1
assert 1-t-2*t>0
w,z=s.symbols('w z')
q=s.Rational(1,2)
P=w**2*(q-z*z)
Y=P**2-w**4/4
g=z-w*z*(1-z)
f=w*w*(l/2-(l+2*b-1)*z*z+w*w*z*z*(1-z*z)/2-(b-g)**2)
U=b*b+f-l*P+Y/2
I=b-w*w/2+P-w*w*(b-g)
S=U-2*b*I+b*b*(1-w*w)-Y
def phi(y,h):
    return 2*a*(1-y)+d*(1-y*y)+(h-a-d*y)**2/d
def rowcheck(poly):
    p=s.Poly(poly,w)
    deg=p.degree()
    assert min(sum(Q(p.nth(j))*Q(comb(i,j),comb(deg,j)) for j in range(i+1))
               for i in range(deg+1))>=0
assert b*b>a+d and (1-b)**2>a
M=2*a*(1-w)+d*(1-w*w)+(b*b-a)**2/d-(2*(b*b-a)-d)*w
rowcheck(H-k*M)
rowcheck(H-k*M-f.subs(z,q))
def coefs(poly):
    X=s.Poly(poly,w,z)
    n=8
    assert X.degree(w)<=n and X.degree(z)<=n
    C = [[Q(X.nth(i,j))/2**j for j in range(n+1)] for i in range(n+1)]
    A = [[0]*(n+1) for _ in range(n+1)]
    for i in range(n+1):
        for j in range(n+1):
            A[i][j] = sum(C[p][q] * Q(comb(i,p)*comb(j,q),comb(n,p)*comb(n,q))
                           for p in range(i+1) for q in range(j+1))
    return A

def cert(n=8):
    def halves(X):
        L,R=[],[]
        for row in X:
            a=[row[0]]
            r=[row[-1]]
            for _ in range(n):
                row=[(u+v)/2 for u,v in zip(row,row[1:])]
                a.append(row[0])
                r.append(row[-1])
            L.append(a)
            R.append(r[::-1])
        return L,R
    def sub(X,Y,Z, depth=0):
        if min(map(min,X))>=0 or (min(map(min,Y))>=0 and min(map(min,Z))>=0):
            return 1,depth
        assert depth<20
        def kids(W): return [F for G in halves(W) for F in halves(list(zip(*G)))]
        cc=[sub(*T,depth+1) for T in zip(kids(X),kids(Y),kids(Z))]
        return sum(i for i,j in cc),max(j for i,j in cc)
    return sub(coefs(H-f+t*S-k*phi(w,U)),coefs(H-f+t*S-k*(2*a*(1-w)+d*(1-w*w))),coefs(a+d*w-U))
print("count and depth",cert())
L=2*b-Q(1,2)+l+H-k*phi(0,(1-b)**2)
p=1-2*(b*b+H)/L
print("p",p,float(p))
assert p>Q(452024698,10**9)

# Principal minors of the circular-coordinate estimate.
r,h,t=s.symbols('r h t',real=True)
for j in (0,2):
 M=s.Matrix([[h,0,-t*(1+j*r)/s.sqrt(2)],[0,-h,t*(1-j*r)/s.sqrt(2)],[-s.sqrt(2)*t,0,-h*(1+j*r)]])
 T=1-r*r
 A=4*(t*t*T+h*h)*s.diag(1+r,1-r,1)-T*M.T*s.diag(1-r,1+r,1)*M
 for i in (1,2,3):
  p=s.Poly(s.expand(A[:i,:i].det()),t,h)
  for ij,c in p.terms():
   assert all(k%2==0 for k in ij)
   u=s.Poly(c,r);n=u.degree()
   m=min(sum(u.nth(h)*s.Rational(comb(l,h),comb(n,h)) for h in range(l+1)) for l in range(n+1))
   assert m>=0 and p.as_expr()!=0

# Rewrite the circular coefficients of B after removing i*m+2*r*Im(m).
for lam in (s.Integer(1), s.I):
    d = s.Matrix(s.symbols("a b d", real=True))
    u = lam*d
    X = s.Matrix([0,0,r])
    V = s.Matrix([t,0,h])
    C = s.Matrix([[1,1,0],[s.I,-s.I,0],[0,0,s.sqrt(2)]])/s.sqrt(2)
    v = C*u
    m = V.dot(v)
    B = -V.cross(v)+2*(s.im(m)*X+s.im(X.dot(v))*V)
    B[2] -= s.I*m+2*r*s.im(m)
    j = 0 if lam == 1 else 2
    M=s.Matrix([[h,0,-t*(1+j*r)/s.sqrt(2)],[0,-h,t*(1-j*r)/s.sqrt(2)],[-s.sqrt(2)*t,0,-h*(1+j*r)]])
    assert (C.conjugate().T*B-s.I*lam*M*d).applyfunc(s.expand)==s.zeros(3,1)
print("circular cross term and leading minors verified")
