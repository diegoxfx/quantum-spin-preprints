"""Certificados para la lectura perfecta de sectores en triángulos con recurso GHZ.

Usa sólo enteros y la biblioteca estándar de Python 3.10 o posterior.
Se verifican todas las entradas en los cuatro bloques, incluida la completitud
del resultado auxiliar. Ninguna prueba depende de optimizadores ni tolerancias.
"""

from itertools import combinations_with_replacement, product
from fractions import Fraction as Fr
from collections import defaultdict
from math import comb, lcm
from pathlib import Path
import lzma
import json

import sys


def configurar(caso):
    # M es el tamaño de la tabla. El caso 8 se construye con dos bloques de 4.
    global CASO, M, N, D, DIM, NUM, DIV, INDICES, K, P
    CASO = caso
    M = 4 if caso == 8 else caso
    NUM, DIV = {5: (2, 1), 8: (1, 2)}.get(caso, (1, 1))
    N = 2**M
    D = N*N
    DIM = D + int(caso <= 4)
    INDICES = [(u,a,b) for u in range(M+1) for a in range(u+1) for b in range(M-u+1)]
    K = len(INDICES)
    P = [int(a == u and b == 0) for u, a, b in INDICES]


def exigir(condicion, mensaje):
    if not condicion:
        raise ArithmeticError(mensaje)


def polinomio(n, a):
    """Coeficientes de (3-z)^a (1+z)^(n-a)."""
    p = [1]
    for j in range(n):
        c, d = (3, -1) if j < a else (1, 1)
        p = [c * x + d * y for x, y in zip(p + [0], [0] + p)]
    return p


def matrices(m, indices):
    cambio = []
    suma = [[] for _ in range(m + 1)]
    for i, (u, a, b) in enumerate(indices):
        r, s = polinomio(u, a), polinomio(m - u, b)
        cambio.append([
            (j, r[c] * s[e]) for j, (v, c, e) in enumerate(indices)
            if v == u and r[c] and s[e]
        ])
        suma[a + b].append((i, comb(a + b, a) * comb(m - a - b, u - a)))
    for i, fila in enumerate(cambio):
        v = [0] * len(indices)
        for j, a in fila:
            for k, b in cambio[j]:
                v[k] += a * b
        exigir(sum(a for j, a in fila) == 2**m, "El cambio no preserva la identidad")
        exigir(v[i] == 4**m and sum(map(abs, v)) == 4**m, "El cambio no es involutivo")
    for fila in suma:
        exigir(sum(a for i, a in fila) == 2**m, "Suma de multiplicidades incorrecta")
        exigir(sum(a * int(indices[i][0] == indices[i][1] and indices[i][2] == 0) for i, a in fila) == 1, "Falta una etiqueta ideal")
    return cambio, suma


def aplicar(tabla, matriz, paso):
    """Aplica una matriz a un eje de la tabla plana, en orden X,Y,Z."""
    salida = []
    for inicio in range(0, len(tabla), K * paso):
        for fila in matriz:
            for p in range(inicio, inicio + paso):
                salida.append(sum(tabla[p + j * paso] * a for j, a in fila))
    return salida


def normalizacion(tabla, suma):
    # La contracción va de izquierda a derecha.
    for paso in (K * K, K, 1):
        tabla = aplicar(tabla, suma, paso)
    exigir(len(tabla) == (M + 1)**3, "Tamaño incorrecto tras sumar")
    return tabla


def expandir(datos):
    den = datos["den"]
    t, k = datos["T"], datos["K"]
    exigir(type(den) is int and den > 0, "Denominador inválido")
    exigir(all(type(x) is int for x in t + k), "Hay una entrada no entera")
    indices_t = combinations_with_replacement(range(K), 3)
    indices_k = (
        (i, j, l) for i in range(K)
        for j, l in combinations_with_replacement(range(K), 2)
    )
    vt = dict(zip(indices_t, t, strict=True))
    vk = dict(zip(indices_k, k, strict=True))
    print("Denominador", den, "entradas de T y K", len(vt), len(vk))
    T, C, Q = [], [], []
    for i, j, l in product(range(K), repeat=3):
        T.append(vt[tuple(sorted((i, j, l)))])
        C.append(vk[i, min(j, l), max(j, l)])
        Q.append(den * P[i] * P[j] * P[l])
    return den, T, C, Q


def comprobar(datos):
    cambio, suma = matrices(M, INDICES)
    print('Factor', NUM, '/', DIV)
    den, T, C, Q = expandir(datos)
    min_diag = min(DIM * t - p for t, p in zip(T, Q))
    exigir(min_diag >= 0, "T no domina P/d")
    print("Mínimo de d T - P en numeradores", min_diag)
    bloques = {}
    for bloque, pasos in (
        ("original", ()), ("A", (K, 1)), ("B", (K * K, K)), ("C", (K * K, 1))
    ):
        t, c, p = T, C, Q
        for paso in pasos:
            t = aplicar(t, cambio, paso)
            c = aplicar(c, cambio, paso)
            if bloque == "A":
                p = aplicar(p, cambio, paso)
        esc = den * N**len(pasos)
        t_aux = [esc - x for x in normalizacion(t, suma)]
        c_aux = [(DIM * DIV - NUM) * esc - DIV * x for x in normalizacion(c, suma)]
        minimos = (min(t), min(c), min(t_aux), min(c_aux))
        exigir(min(minimos) >= 0, "Falla la positividad en " + bloque)
        print(bloque, "mínimos escalados de T, K, T_aux, K_aux", *minimos)
        if CASO == 8:
            bloques[bloque] = (2*esc, [2*u for u in t], [x+2*y for x,y in zip(t,c)], [2*z for z in p])
        if bloque == "A":
            margen = min(DIV * y - abs(DIV * z - NUM * x) for x, y, z in zip(t, c, p))
            margen_aux = min(y - NUM * x for x, y in zip(t_aux, c_aux))
            exigir(min(margen, margen_aux) >= 0, "Falla la comparación en A")
            print("Mínimos de la comparación en A y su resto", margen, margen_aux)
    print("Tablas verificadas para m =", M, "y factor", NUM, "/", DIV)
    if CASO == 8:
        comprobar_ocho(bloques, suma)





def comprobar_ocho(bloques, suma):
    """Cuadrado promediado del auxiliar de cuatro y ajuste de dos caras."""
    exigir(M == 4 and (NUM, DIV) == (1, 2), "Auxiliar incorrecto")
    ind8 = [(u,a,b) for u in range(9) for a in range(u+1) for b in range(9-u)]
    L, _ = matrices(8, ind8)
    lookup = {p:i for i,p in enumerate(ind8)}
    pico = [INDICES.index((y,y,4-y)) for y in range(5)]
    particiones = [[] for _ in ind8]
    for i,(u,a,b) in enumerate(INDICES):
        for j,(v,c,d) in enumerate(INDICES):
            total = lookup[u+v,a+c,b+d]
            peso = (comb(a+c,a)*comb(b+d,b)*comb(u+v-a-c,u-a)
                    *comb(8-u-v-b-d,4-u-b))
            particiones[total].append((i,j,peso))
    exigir(all(sum(v for i,j,v in p)==70 for p in particiones), "Partición 4+4")
    archivos = Path(__file__).with_name("delta_8.json.xz")
    with lzma.open(archivos, "rt", encoding="utf8") as f:
        partes = json.load(f)
    exigir(all(type(d) is int and d>0 for d,_ in partes), "Escala no entera")
    den = lcm(*(d for d,_ in partes))
    delta = defaultdict(int)
    for d, filas in partes:
        for i,y,j,v in filas:
            exigir(all(type(x) is int for x in (i,y,j,v)), "Fila no entera")
            exigir(0<=i<len(ind8) and 0<=j<len(ind8) and 0<=y<=8, "Fuera de rango")
            delta[i,y,j] += v*(den//d)
    pesos = defaultdict(int)
    for (i,y,j),v in delta.items():
        u,a,b = ind8[i]
        w,c,e = ind8[j]
        exigir(c+e<8 and (a!=u or b!=0), "Ajuste sobre una fila fija")
        pesos[a+b,c+e] += (v*comb(8,y)*comb(a+b,a)*comb(8-a-b,u-a)
                           *comb(c+e,c)*comb(8-c-e,w-c))
    exigir(not any(pesos.values()), "El ajuste no suma cero")
    columnas = [[] for _ in ind8]
    for j,fila in enumerate(L):
        for i,w in fila:
            columnas[i].append((j,w))

    def transformar(tabla, eje):
        r = defaultdict(int)
        for clave,v in tabla.items():
            for j,w in columnas[clave[eje]]:
                k = clave[:eje]+(j,)+clave[eje+1:]
                r[k] += v*w
        return {k:v for k,v in r.items() if v}

    dx, dz = transformar(delta,0), transformar(delta,2)
    cruzada = transformar(dx,2)

    def maximos(tabla):
        vals = defaultdict(int)
        for (i,y,j),v in tabla.items():
            key = (ind8[i][0], y, ind8[j][0])
            vals[key] = max(vals[key],abs(v))
        return sum(v*comb(8,x)*comb(8,y)*comb(8,z) for (x,y,z),v in vals.items())

    for letra,tabla,lim in (("X",dx,7),("Z",dz,80)):
        exigir(maximos(tabla)<=lim*den*65536, "Máximo del ajuste en "+letra)
    print("Ajustes en la cara",len(delta),"y tras cambio de corte",len(cruzada))
    for bloque,(esc,t,g,q) in bloques.items():
        # Un índice en la tabla de cuatro describe una palabra de entrada
        # y un anuncio. El máximo se toma antes de sumar sobre anuncios.
        hmax = defaultdict(int)
        riesgo = []
        for pos,(i,j,l) in enumerate(product(range(K),repeat=3)):
            debil = g[pos]+q[pos] < 4*t[pos] if bloque=="A" else g[pos]<2*t[pos]
            if debil:
                key = (INDICES[i][0], INDICES[j][0], INDICES[l][0])
                hmax[key] = max(hmax[key],t[pos])
                if sum(INDICES[j][1:])==4:
                    riesgo.append((i,INDICES[j][0],l))
        total = sum(v*comb(4,x)*comb(4,y)*comb(4,z) for (x,y,z),v in hmax.items())
        limite = {"original":6,"A":12,"B":18,"C":18}[bloque]
        exigir(total<=limite*esc,"Exceso en las filas de riesgo de "+bloque)
        # Presupuesto al promediar dos copias sobre las posiciones.
        gt = normalizacion(g,suma)
        tt = normalizacion(t,suma)
        cotas = {}
        for j,l in product(range(5),repeat=2):
            vals = [(a*5+j)*5+l for a in range(5)]
            cotas[j,l] = max(gt[p] for p in vals)
            if ((bloque in ("A","B") and j==4) or
                    (bloque in ("A","C") and l==4)):
                exigir(all(tt[p]==esc for p in vals), "T incompleta en una cara")
        ordinario = [1-Fr(31,40)**j*Fr(37,40)**(8-j) for j in range(9)]
        traspuesto = [1-Fr(17,20)**(8-j) for j in range(9)]
        exigir(min(ordinario)>=Fr(9,20) and min(traspuesto[:-1])>=Fr(3,20),
               "Filtro sin el margen requerido")
        yv = traspuesto if bloque in ("A","B") else ordinario
        zv = traspuesto if bloque in ("A","C") else ordinario
        def divide(r):
            return [(i,r-i,comb(r,i)*comb(8-r,4-i))
                    for i in range(max(0,r-4),min(r,4)+1)]
        for j,l in product(range(9),repeat=2):
            aux = sum(a*b*cotas[i,k]*cotas[h,v]
                      for (i,h,a),(k,v,b) in product(divide(j),divide(l)))
            resto = Fr(65536)-Fr(aux,(70*esc)**2)
            filtro = yv[j]*zv[l]
            exigir(resto>=18000*filtro+(2 if filtro else 0),
                   "Presupuesto insuficiente en "+bloque)
        if bloque not in ("A","B"):
            continue
        # Sólo hay que revisar las entradas alteradas y las sumas de dos
        # entradas de riesgo. En las otras basta la desigualdad por producto.
        ajuste = delta if bloque=="A" else cruzada
        escala = den if bloque=="A" else 65536*den
        objetivo = set(ajuste)
        def juntar(i,j):
            return lookup[tuple(a+b for a,b in zip(INDICES[i],INDICES[j]))]
        for (i,y,j),(a,w,b) in product(riesgo,repeat=2):
            objetivo.add((juntar(i,a),y+w,juntar(j,b)))
        for i,y,j in objetivo:
            v = 0
            for a,b,c in divide(y):
                for l,r,w in particiones[i]:
                    for h,z,k in particiones[j]:
                        p1 = (l*K+pico[a])*K+h
                        p2 = (r*K+pico[b])*K+z
                        if bloque=="A":
                            val = g[p1]*g[p2]+q[p1]*q[p2]-2*t[p1]*t[p2]
                        else:
                            val = g[p1]*g[p2]-t[p1]*t[p2]
                        v += c*w*k*val
            exigir(v*escala + ajuste.get((i,y,j),0)*esc**2*70**3>=0,
                   f"Falla la cara de {bloque} en {(i,y,j)}")
        print("Filas especiales comprobadas en",bloque,len(objetivo))
    alfa = (Fr(3,2)*12**2/Fr(3,20)**2
            + 2*(Fr(3,4)*18**2+7)/(Fr(3,20)*Fr(9,20))
            + (Fr(3,4)*6**2+2*80)/Fr(9,20)**2)
    exigir(alfa<=18000,"Exceso total")
    print("Presupuesto de corrección",alfa,"<= 18000")
    print("Certificado correcto para m = 8 y d = 65536")



def verificar(caso):
    configurar(caso)
    prefijo = "aux_" if caso in (5, 8) else "ppt_"
    ruta = Path(__file__).with_name(f"{prefijo}{M}.json.xz")
    print("Caso", caso, "archivo", ruta.name, flush=True)
    with lzma.open(ruta, "rt", encoding="utf8") as entrada:
        comprobar(json.load(entrada))
    if caso != 8:
        print("Dimensión suficiente", DIM, "en", caso, "triángulos", flush=True)


def principal():
    # Sin argumentos se revisa el paquete entero. 9 requiere los dos auxiliares.
    elegidos = [int(x) for x in sys.argv[1:]] or [1,2,3,4,5,8,9,6,7]
    exigir(all(1 <= i <= 9 for i in elegidos), "Elija casos del 1 al 9")
    hechos = set()
    for i in elegidos:
        for caso in ((5, 8) if i == 9 else (i,)):
            if caso not in hechos:
                verificar(caso)
                hechos.add(caso)
        if i == 9:
            print("Los factores 2 y 1/2 dan dimensión suficiente 262144 para m = 9")
    print("Verificaciones completadas")


if __name__ == "__main__":
    principal()
