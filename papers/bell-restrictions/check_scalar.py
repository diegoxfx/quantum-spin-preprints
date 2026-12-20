"""Exact algebra in the scalar reduction. Requires SymPy."""
import sympy as sp

m, n, ell, t, P, N = sp.symbols("m n ell t P N")
a, b = m+n, m-n
s = a*b*ell
r = 1-t**2
y, z = ell*(m*m+n*n), ell*m

def verify(label, expression):
    if sp.cancel(expression) != 0:
        raise ArithmeticError(label)
    print("OK", label)

for f in (-1, 1):
    u, v = b*ell-t, a*ell-f*t
    X = (1+f*t*b)*u + (1+t*a)*v
    E = (a*a+b*b+2+2*t*(a+f*b)+b*b*u*u+a*a*v*v+X*X/(2*r)-8*s)/2
    if f == 1:
        formula=(m-z)**2+(1-y+t*(m-z))**2/r+n*n*(1+6*ell+(2*m*ell-t)**2)
    else:
        last = m*m*((1+ell)*t+2*n*ell)**2
        formula=m*m*(1-ell)**2+(y-1)**2+n*n*(1+6*ell)+2*n*t*(1+y)+n*n*t*t+last/r
        D=n*n+m*m*(1+ell)**2
        L=n*(1+y+2*m*m*ell*(1+ell))
        C=m*m*(1-ell)**2+(y-1)**2+n*n*(1+6*ell)+4*m*m*n*n*ell*ell
        verify("lower quadratic",formula-last/r+last-D*t*t-2*L*t-C)
    verify(f"corner f={f}",E-formula)

res=sp.Poly(D*C-L**2,m,n)
if any(i%2 or j%2 for i,j in res.monoms()):
    raise ArithmeticError("odd exponent")
poly=sp.expand(sum(coef*(P+N)**(i//2)*N**(j//2)
                   for (i,j),coef in res.terms()))
c0=P*(1+ell)**2*((P*ell-1)**2+P*(ell-1)**2)
c1=P**2*ell**2*(1+ell)*(1+5*ell)+2*P*(ell**4-3*ell**2-4*ell+2)+(1+ell)**2
c2=8*P*ell**4+4*P*ell**3+ell**4+2*ell**3-4*ell+4
c3=4*ell**4
verify("four coefficients",poly-(c0+c1*N+c2*N**2+c3*N**3))
verify("tangent",2*ell**3-3*ell/2+sp.Rational(1,2)-(ell+1)*(2*ell-1)**2/2)
verify("square-root comparison",(1+ell)*(1+5*ell)-(1+2*ell)**2-ell*(ell+2))
verify("arithmetic-geometric estimate",
       ell*(1+ell)*(1+2*ell)+(ell**4-3*ell**2-4*ell+2)
       -(ell**4+2*ell**3-3*ell+2))
