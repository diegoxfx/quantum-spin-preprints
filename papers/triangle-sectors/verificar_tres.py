"""Comprobación racional de la tabla PPT para los tres anuncios."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError('Ejecute sin optimización de aserciones')


def tabla(n):
    d = n * n
    if n == 2:
        return [
            [(240, 0, 120, 0), (432, -96, -108, 24), (48, 96, -12, -24)],
            [(428, 136, 163, -34), (472, -136, 152, -236), (1260, 0, -315, 270)],
            [(480, 0, 60, 0), (1344, 48, 6, -48), (336, -48, -66, 48)],
        ], 720
    t = Q(1, d + 1)
    h = Q(d - 1, 2)
    z = Q(n + 1, 2 * n)
    T = [(1-2*t, 0, 2*t/d, 0), (t, 0, -t/d, 0), (t, 0, -t/d, 0)]
    G = [(h+1, 0, 0, 0), (h-1, 0, Q(1,d), -h/d), (1, 0, Q(-1,d), h/d)]
    M = [d-1-(n+2)*z-2, (n+1)*z+1, z+1]
    return [T, [tuple(a-b for a,b in zip(g,v)) for g,v in zip(G,T)],
            [(m,0,0,0) for m in M]], 1


def comprobar(n):
    d = n*n
    tablas, den = tabla(n)
    casos = [([0,1],[-1,1]), ([0,1],[0,d]), ([Q(-1,n),Q(1,n)],[0,-n,n])]
    for bloque, (xs, fs) in enumerate(casos):
        for x, f in product(xs,fs):
            p = [Q(1+f,2), (1-x)*Q(1-f,2), x*Q(1-f,2)]
            vals = [[Q(a+b*x+c*f+e*x*f,den) for a,b,c,e in filas] for filas in tablas]
            assert [sum(row) for row in vals] == [1,d-1,d-1]
            assert all(z >= 0 for row in vals for z in row)
            for h in range(3):
                t = vals[0][h]
                if bloque == 0:
                    assert d*t >= p[h]
                else:
                    assert vals[bloque][h] >= abs(p[h]-t)


if __name__ == "__main__":
    for n in [*range(2,130), 256, 1024, 65536, 10**30]:
        comprobar(n)
    print("Tabla n=2 y muestras de la fórmula general verificadas con fracciones.")
