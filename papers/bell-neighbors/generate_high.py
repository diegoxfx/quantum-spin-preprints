"""Generate exact coefficients for the high certificate in an empty directory."""
from flint import fmpq_mpoly_ctx, fmpq

ctx = fmpq_mpoly_ctx.get(['v','e','o','j','x','z','p','rho'])
v, e, o, j, x, z, p, rho = ctx.gens()
zero = 0*v
f, aa = v*v, 1-v*v


class Matrix:
    def __init__(s, a, b, c, d):
        s.a, s.b, s.c, s.d = a+zero, b+zero, c+zero, d+zero

    def __add__(s, t):
        return Matrix(s.a+t.a, s.b+t.b, s.c+t.c, s.d+t.d)

    def __sub__(s, t):
        return Matrix(s.a-t.a, s.b-t.b, s.c-t.c, s.d-t.d)

    def __mul__(s, t):
        return Matrix(s.a*t, s.b*t, s.c*t, s.d*t)

    def __matmul__(s, t):
        return Matrix(s.a*t.a+s.b*t.c, s.a*t.b+s.b*t.d,
                      s.c*t.a+s.d*t.c, s.c*t.b+s.d*t.d)

    def trans(s):
        return Matrix(s.a, s.c, s.b, s.d)

    def tr(s):
        return (s.a+s.d)/2

    def det(s):
        return s.a*s.d-s.b*s.c

    def adj(s):
        return Matrix(s.d, -s.b, -s.c, s.a)


I = Matrix(1,0,0,1)
N = Matrix(1,0,0,-1)
X = Matrix(0,o,o,0)
S = X@N
Y = N+S
D, D0 = I+N*v, I-N*v
J = (I+N*e+X)*j
P, T = I-J, I+Y*v
ell = fmpq(1)
# Multiply M0 and its adjoint by p=exp(i phi) to avoid negative powers.
M0 = I*p - N*(p*v*x) - Matrix(0,z*p*p,z,0)*v
l = 1-f*x
b = x*rho
d, gamma = f*b, 1-f/2
J3 = J@J@J
F = S*(v*(l/2+d)/2)-T@(I-J3)*b
C = (M0@M0*aa + D@M0@M0@D)*(l*l/2)
L = (M0@(D+S*(v*gamma)))*(l/2+d)+(D@M0)*(l/2)
Lt = ((D-S*(v*gamma))@M0)*(l/2+d)+(M0@D)*(l/2)
yy = Y@J
V = J*(1-o*o)-yy@yy
H = Matrix((1+v)*V.a, aa*V.b, aa*V.c, (1-v)*V.d)
Cw = Matrix(1,0,0,2*(1-v))
H = Cw@H@Cw
G = D-H*(ell**2*f)
R = Cw@D@((Y@P@Y+N@Y@P)*(l/2)+Y@P@T@J3*(v*b))*ell-H*(ell**2*l)
bb = (o*o*(1-j)*l*l/2 - 2*b*(P@T@J3@(I*l+J3*d)@T).tr()
      + 2*l*(R@J).tr() + ell**2*l*l*(H@J).tr())
Z = M0@F*l
Zt = F.trans()@M0*l


def polynomials():
    ca, ga = C.adj(), G.adj()
    aux = G.det()*C.tr()-aa*(L@ga@Lt).tr()
    det = C.det()*G.det()-2*aa*(Lt@ca@L@ga).tr()+aa**2*L.det()*Lt.det()
    # Block adjugate with off-diagonal blocks a*b0 and a*b1.
    aa0 = ca*G.det()-(L@ga@Lt).adj()*aa
    aa1 = ga*C.det()-(Lt@ca@L).adj()*aa
    b0 = Lt.adj()*(aa*L.det())-ca@L@ga
    b1 = L.adj()*(aa*Lt.det())-ga@Lt@ca
    m0 = aa0@Z-b0@R
    m1 = aa1@R-b1@Z*aa
    w = (Zt@m0*aa+R.trans()@m1)@J
    return aux, det, bb*det-f*w.tr()


def write_coefficients(a, degree, name):
    terms = a.to_dict()
    stages = [{} for _ in range(3)]
    for key, coeff in terms.items():
        i, E, O, J, X, Z, P, r = map(int, key)
        harmonic = P-degree
        if abs(harmonic) > 2 or i < degree:
            raise ArithmeticError("Unexpected degree")
        if coeff != terms[(*key[:6], 2*degree-P, r)]:
            raise ArithmeticError("Angular symmetry")
        if harmonic < 0:
            continue
        if not O % 2 == Z % 2 == harmonic % 2:
            raise ArithmeticError("Parity")
        stages[harmonic][(i-degree, E, O//2, J, X, Z//2, 0, r)] = coeff

    for n, stage in enumerate(stages):
        if not stage:
            if name == "A" and n == 2:
                continue
            raise ArithmeticError("Missing harmonic")
        # From here v,e,o,j,x,z,rho encode w,q,y,1-u,h,lambda,rho.
        raw = ctx.from_dict(stage)
        transformed = raw.compose(1-v,e,o,j,z*x,z*z*x*(1-x),p,rho)
        if n == 1:
            transformed *= z
        parts = {}
        N, maxj = (6, 11) if name == 'P' else (4, 4)
        for key, coeff in transformed.terms():
            i, E, O, J, X, Z, P, r = map(int,key)
            shift = N + J - E - 2*O - (n % 2)
            if shift < 0 or J > maxj or P:
                raise ArithmeticError("Denominator exponent")
            parts.setdefault((shift,J),{})[key] = coeff
        q = zero
        for (shift,J), part in parts.items():
            a0 = ctx.from_dict(part).compose(v,o-e,4*e*o,j,x,z,p,rho)
            q += a0 * (2+e-o)**shift * (2+2*e)**(maxj-J)
        del parts, transformed
        q = q.compose(v,e,o,1-j,x,z,p,rho)
        filename = name+str(n)+'.dat'
        print(filename, len(q), q.degrees(), flush=True)
        with open(filename, 'x', encoding='ascii') as fs:
            print(N, maxj, 1, len(q), *q.degrees(), file=fs)
            for key, coeff in q.terms():
                if coeff.q != 1 or key[6] != 0:
                    raise ArithmeticError("Noninteger coefficient")
                print(*key, int(coeff), file=fs)


if __name__ == "__main__":
    for polynomial, n, filename in zip(polynomials(), (2,4,4), ("A","D","P")):
        write_coefficients(polynomial, n, filename)
