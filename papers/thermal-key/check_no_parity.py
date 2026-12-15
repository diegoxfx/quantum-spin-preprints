"""Certificado racional para cualquier POVM de Eve sobre una copia.
Orden de los bits de cada fila x,y,i,j donde i,j son los escudos.
The proof is in the appendix on the parity assumption.
"""
from fractions import Fraction as F
sectores = [
    ([0, 4, 7, 8, 11, 12], [
        [78255645, -34012467, -8881985, -8587220, -8784983, 67563794],
        [-34012467, 102215701, -1092652, 67563794, 71482327, 8595847],
        [-8881985, -1092652, 101770313, 71479169, -72589152, 8793314],
        [-8587220, 67563794, 71479169, 102218645, -1090470, 34029597],
        [-8784983, 71482327, -72589152, -1090470, 101773072, 8873054],
        [67563794, 8595847, 8793314, 34029597, 8873054, 78262224],
    ]),
    ([1, 9, 10, 14], [
        [70347329, 8732165, -8784983, 71482327],
        [8732165, 1083938, -1090470, 8873054],
        [-8784983, -1090470, 1097090, -8926724],
        [71482327, 8873054, -8926724, 72635643],
    ]),
    ([2, 5, 6, 13], [
        [72634893, -8881985, 8935491, 71479169],
        [-8881985, 1086132, -1092652, -8740659],
        [8935491, -1092652, 1099257, 8793314],
        [71479169, -8740659, 8793314, 70341840],
    ]),
    ([3, 15], [
        [72589163, -72589152],
        [-72589152, 72589162],
    ]),
]
def trans(A):
    return [list(x) for x in zip(*A)]
def mul(A,B):
    return [[sum(x*y for x,y in zip(u,v)) for v in trans(B)] for u in A]
def ident(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]
def tr(A):
    return sum(row[i] for i,row in enumerate(A))
def solve(A,B,check_PD=False):
    n=len(A)
    if check_PD:
        assert A==trans(A)
    C=[list(map(F,a+b)) for a,b in zip(A,B)]
    for p in range(n):
        v=C[p][p]
        if check_PD:
            assert v>0
        C[p]=[z/v for z in C[p]]
        for i in range(n):
            if i!=p:
                C[i]=[x-C[i][p]*y for x,y in zip(C[i],C[p])]
    return [row[n:] for row in C]
def positive(A):
    solve(A,ident(len(A)),True)
n=16
X=[[F(0)]*n for _ in range(n)]
for ids,block in sectores:
    for i,row in zip(ids,block):
        for j,v in zip(ids,row):
            X[i][j]=F(v)
positive(X)
for i in range(n):
    for j in range(n):
        mask=(i^j)&5
        assert X[i][j]==X[i^mask][j^mask]
T=tr(X)
Y=[1]*4+[-1]*4+[1]*4+[-1]*4
Z=[1]*4+[-1]*8+[1]*4
tm,tp=F(171572,1000000),F(171573,1000000)
assert (3-tp)**2<8<(3-tm)**2
alpha=F(23,20)
O=[1-alpha*(z-tm) for z in Z]
assert min(O)>0
# Cota escalar. Usamos 0.69 < log(2) < 0.70.
assert F(69,100)<2*(F(1,3)+F(1,81))
assert 2*(F(1,3)+F(1,81)+F(1,5*3**5)*F(9,8))<F(7,10)
h=1+F(2,5)*F(1,25)
assert (h+alpha**2*h**2/100)*F(100,138)<F(3,4)
# Proyector ortogonal sobre el espacio generado por seis columnas de X.
B=[[row[i] for i in [0,1,2,3,4,7]] for row in X]
BT=trans(B)
G=mul(BT,B)
Pi=mul(B,solve(G,BT,True))
assert mul(Pi,Pi)==Pi==trans(Pi)
for sign in [-1,1]:
    positive(mul(BT,[[x*(F(2,25)+sign*y) for x in row] for row,y in zip(B,Y)]))
e=1-tr(mul(X,Pi))/T
# Minimizamos tr X M O^{-1} M^T en M=Y+K, con K antisimetrica.
M=[[F(y*(i==j)) for j in range(n)] for i,y in enumerate(Y)]
for ids,_ in sectores:
    pairs=[(i,j) for i in ids for j in ids if i<j]
    A=[]; R=[]
    for i,j in pairs:
        # El gradiente se anula si X M O^{-1} es simetrica.
        A.append([((b==j)*X[i][a]-(a==j)*X[i][b])/O[j]
                  -((b==i)*X[j][a]-(a==i)*X[j][b])/O[i] for a,b in pairs])
        R.append([X[i][j]*(Y[i]/O[i]-Y[j]/O[j])])
    for (i,j),s in zip(pairs,solve(A,R,True)):
        M[i][j]=s[0]
        M[j][i]=-s[0]
for i in range(n):
    for j in range(n):
        assert M[i][j]+M[j][i]==2*Y[i]*(i==j)
W=mul([[a/b for a,b in zip(row,O)] for row in M],trans(M))
v=tr(mul(X,W))/T
g=(sum(X[i][i]*Z[i] for i in range(n))/T-tp)/4
gap=g-F(3,4)*v-12*e
assert g>F(934,10**6) and v<F(1199,10**6) and 0<=e<F(12,10**8)
assert gap>F(33,10**6)
print('T =',T)
for name,u in [('g',g),('v',v),('e',e),('cota del exceso',gap)]:
    print(name, float(u))
