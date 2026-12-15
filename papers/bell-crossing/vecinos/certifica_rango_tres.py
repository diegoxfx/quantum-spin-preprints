# Prueba racional de la hoja y el promedio en x=1.
# Python 3.9 o posterior. No usa aritmética de coma flotante.
from fractions import Fraction as F
from math import isqrt


def hoja(y, Y, t, T, k, K):
    """Minúsculas para extremos inferiores, mayúsculas para superiores."""
    Rmax, Rmin = 1-y*y, 1-Y*Y
    amin = (1+y+k)**2
    H = (F(23, 5)*T*Rmax)**2/amin - Rmin
    if H < 0:
        return True
    x = 1-Y
    if x <= (1-t)*K:
        return False
    E = T*x*K/(100*(x-(1-t)*K))
    D = F(1, 4) if 2*t <= 1 <= 2*T else max(t*(1-t), T*(1-T))
    y0, k0 = (Y+y)/2, (K+k)/2
    z, R0 = 1+y0+k0, 1-y0**2
    b0 = z*z/(32*D)
    c0 = b0/R0
    puntos = []
    for l in (k, K):
        for w in (y, Y):
            u = 1+2*(l-k0+w-y0)/z
            puntos.append((l, w, b0*u, c0*(u+2*y0*(w-y0)/R0)))

    def prueba(B):
        if B <= 0:
            return False
        for l, w, b, q in puntos:
            M = l*w+l*l/(4*B) if 2*B >= 1 else (l+2*w)**2/(4*B)-(l+2*w)*w
            if b-M-max(0, B-q)*H <= E:
                return False
        return True

    if prueba(c0) or prueba(F(1, 2)):
        return True
    # Solo propone valores de B. La validez depende únicamente de prueba(B).
    b = F(500000, 1+isqrt(10**12*H.numerator//H.denominator))
    return prueba(k0*b) or prueba((k0+2*y0)*b)


p, a = F(23, 20), F(1, 10)


def promedio(v, V, c, C):
    """La primera variable es w=√(1+d), antes del truncamiento."""
    d, D = v*v-1, V*V-1
    b = max(d, -D, F(0))
    y = 1-2*(b*b+c*c)
    if y <= 0 or 2*y*C*C <= b*b*(1-D):
        return True
    if V <= p:
        if C <= a*v:
            return True
        m = V*(1-d+a*a)-2*a*c
        n = max(0, C-a*v)
        return m*m+V*V+2*y*n*n < 2
    if c*p < a*V*V:
        return False
    m = p*(1-d)+a*a*V*V/p-2*a*c
    n = C-a*v*v/p
    return m*m+(V*V/p)**2+2*y*n*n < 2


def cubrir(cajas, prueba, pesos):
    n = 0
    while cajas:
        x = cajas.pop()
        n += 1
        if prueba(*x):
            continue
        i = max(range(0, len(x), 2),
                key=lambda i: (x[i+1]-x[i])*pesos[i//2])
        if x[i+1]-x[i] < F(1, 10**9):
            raise ValueError(x)
        m = (x[i]+x[i+1])/2
        cajas.extend([x[:i]+(m,)+x[i+1:], x[:i+1]+(m,)+x[i+2:]])
    print(prueba.__name__, n)


if __name__ == '__main__':
    cubrir([(F(0), F(23, 25), F(1, 5), F(1), F(0), F(18, 5))],
           hoja, [2, 2, 1])
    cubrir([(F(1, 2), p, F(0), F(3, 4)), (p, F(4, 3), F(0), F(3, 4))],
           promedio, [1, 1])
