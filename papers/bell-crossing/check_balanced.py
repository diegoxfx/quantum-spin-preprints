"""Comprobaciones simbólicas de los pasos algebraicos de la sección 15 de bell-crossing.pdf. Requiere SymPy."""
import sympy as sp

I = sp.eye(2)
tr = sp.trace
i = sp.I


def sym(names):
    return sp.symbols(names, real=True)


def zero(expr):
    if isinstance(expr, sp.MatrixBase):
        for val in expr:
            zero(val)
        return
    assert sp.expand(expr) == 0, expr


def mat(name):
    return sp.Matrix(2, 2, sp.symbols(name + "0:4"))


def cmat(name):
    return sp.Matrix(2, 2, sym(name + "0:4")) + i * sp.Matrix(2, 2, sym(name + "4:8"))


def norm2(X):
    return tr(X.H * X)


def real(x):
    return (x + sp.conjugate(x)) / 2


def off(X):
    return sp.Matrix([[0, X[0, 1]], [X[1, 0], 0]])


def traceless(X):
    return X - I * tr(X) / 2


r, x, y, k = sym("r x y k")
R = sp.diag(1 + r, 1 - r)
g = R.det()
G = cmat("g")
G = (G + G.H) / 2
N = cmat("n")
H = I + G - N - N.H
delta = tr(H) - 8 * k
zero(R**2 - 2 * R + g * I)
zero(tr(R**2 * H) + g * delta - 2 * tr(R * H) + 8 * k * g)
# J antihermítica unitaria fuera de diagonal.
a, b = sym("a b")
J = sp.Matrix([[0, a + i * b], [-a + i * b, 0]])
Zrel = (1 + x) * I + y * J
zero(J.H + J)
zero(J.H * J - (a*a + b*b) * I)
scalar = tr(Zrel * G * Zrel.H) + 2 - 2 * real(tr(Zrel * N)) - k * tr(R * (Zrel + I) * (Zrel + I).H)
poly = delta + (tr(G) - 2 + delta) * x - 2 * real(tr(J * N)) * y + (tr(G) - 2 * k) * (x**2 + (a*a+b*b) * y**2)
zero(scalar - poly)
E = off((N - N.H) / 2)
zero(E.H * E - norm2(E) / 2 * I)
zero(real(tr(E * N)) + norm2(E))
zero(delta * (tr(G) - 2*k) - (tr(G) - 2 + delta)**2 / 4
     - (2 * delta * (1 - k) - (tr(G) - 2 - delta)**2 / 4))
# La matriz A tiene las mismas trazas de potencias que RN.
U, Z, V = mat("U"), mat("Z"), mat("V")
zero(tr(U * Z * V) - tr(Z * V * U))
zero(tr((U * Z * V)**2) - tr((Z * V * U)**2))
B = cmat("B")
B0 = traceless(B)
W = I + B0
zero(norm2(W) - 2 * real(tr(B.H * W)) - (2 - 2 * real(tr(B)) - norm2(B0)))
zero(tr(R**2 * G) + 2 - 2 * real(tr(R*N)) - tr(R**2 * H)
     + norm2(R - I) - 2 * real(tr((R-I) * R*N)))
# Dos cotas inferiores de |tr A_0^2| en la base de Pauli.
x1, x2, x3, y1, y2, y3 = sym("x1 x2 x3 y1 y2 y3")
A0 = ((x1+i*y1) * sp.diag(1, -1) + (x2+i*y2) * sp.Matrix([[0,1],[1,0]])
      + (x3+i*y3) * sp.Matrix([[0,-i],[i,0]])) / sp.sqrt(2)
zero(tr(A0**2) - sum((p + i*q)**2 for p,q in [(x1,y1), (x2,y2), (x3,y3)]))
zero(norm2(off((A0-A0.H)/2)) - y2**2 - y3**2)
lower_re = real(tr(A0**2))
lower_triangle = x1**2 + y1**2 - x2**2 - y2**2 - x3**2 - y3**2
zero((lower_re + lower_triangle)/2 - (x1**2 - y2**2 - y3**2))
zero(-norm2(R-I) + 2 * real(tr((R-I)*A0)) - x1**2 + (sp.sqrt(2)*r - x1)**2)
print("Identidades simbólicas verificadas.")
# Comprobaciones adicionales del reescalado en la sección 15
c, j, ss, ell, n, lam, b, dA, g, t, h = sym("c j s ell n lam b dA g t h")
p2 = 4 + ss**2
# F con W=cI y (x,y)=2(2,s)/p², antes de fijar s=j/c.
scalar = 4*ell + p2 * 2*c**2 - 4*c*(2*n+ss*j)
zero(scalar/2 - (2*(ell+2*c**2-2*c*n)-j**2+(c*ss-j)**2))
# Parte derecha del test escalar, con p^2=4+s^2.
a11,a12,a22 = sym("a11 a12 a22")
B=sp.Matrix([[a11,a12],[a12,a22]])
v=sp.Matrix([2,ss])
e=sp.Matrix([1,0])
z=2*v+c*p2*e
zero((z.T*B*z)[0] - (4*(v.T*B*v)[0] + 4*c*p2*(v.T*B*e)[0] + c**2*p2**2*a11))
# La proyección y la combinación de los coeficientes.
A = mat("A")
zero(tr(R.adjugate()*A.adjugate()) - tr(R*A))
LHS = 2*lam*g*dA*(1+c)**2 + 8*b*lam*g*h
zero(LHS - 8*lam*g*(dA*(1+c)**2/4 + b*h))
# Cauchy con dos denominadores.
u,v,a,b = sym("u v a b")
zero((u**2*b+v**2*a)*(a+b)-a*b*(u+v)**2-(b*u-a*v)**2)
print("Blanqueo y escalas verificados.")
