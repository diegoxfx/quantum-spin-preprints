"""Rational certificate for three game steps from the identity of order three.

Requires SymPy for exact polynomial manipulation. No optimizer or
floating point input. Run with assertions enabled.
"""
from math import comb, factorial
from itertools import product
from collections import Counter
import sympy as S
assert __debug__
R=S.Rational
b,c,l=S.symbols("b c l")
s=b+c
t=l*(1+s*s)/(1-2*l)
K=R(3,2)-9*l/4
u=s*s+t
F=1/(1+t)+b*b/(u-c*(2+c))+c/(2+c)
D=(1+t)*(u-c*(2+c))*(2+c)*(1-2*l)**2*4
P=S.cancel((K-F)*D)
assert S.Poly(P,b,c,l).domain==S.ZZ
H=S.Matrix([P,P.diff(b),P.diff(c)])
B=S.Matrix([b,c,l])
J=H.jacobian(B)
center=S.Matrix([R('0.889948009933304734227348285'),
                 R('0.121579905412478685612155966'),
                 R('0.286041570662786034302907945')])
radius=R(1,10**25)
def at(expr):
    return expr.xreplace(dict(zip(B,center)))
def mass(poly):
    return sum(abs(a) for a in S.Poly(poly,*B).coeffs())
def proof_root():
    assert all(0<i-radius<i+radius<1 for i in center)
    M=at(J).inv()
    norm=max(sum(abs(y) for y in M.row(i)) for i in range(3))
    lips=max(sum(mass(J[i,j].diff(v)) for j in range(3) for v in B)
              for i in range(3))
    assert norm*lips*radius<R(1,100)
    assert max(map(abs,M*at(H)))<radius/100
    assert R(286,1000)<center[2]-radius<center[2]+radius<R(287,1000)
    exact=at(K+3*l)
    assert R("1.71453117799708952572718")<exact-radius
    assert exact+radius<R("1.71453117799708952572719")
    print("Unique root in the specified closed cube by contraction.")

def prove_positive(expr):
    # All non-constant partial derivatives bounded on the unit cube.
    for a in S.cancel(expr).as_numer_denom():
        sign=S.sign(at(a))
        assert sign!=0 and abs(at(a))>radius*sum(mass(a.diff(v)) for v in B)
    assert at(expr)>0

def proof_primal():
    r=S.Matrix([1,b,c])
    h=S.Matrix([1+t,u-c*(2+c),c*(2+c)])
    A=S.Matrix([[1,0,0],[1,0,1],[0,1,1]])
    U=A-l*S.ones(3)
    assert all(S.cancel(v-w**2)==0 for v,w in zip(U*h,A*r))
    coeff=S.Matrix([(v/w)**2 for v,w in zip(r,h)])
    p=(U.T.inv()*coeff)
    assert at(U.det())!=0
    for expr in list(h)+list(p)+[sum(p)*sum(h)-3]:
        prove_positive(expr)
    print("Positive branch weights and first trace above 3.")

def bern_lam(poly):
    # Change the last variable to Bernstein coefficients on the
    # contraction interval. All rows share a positive scale factor.
    pol=S.Poly(poly,b,c,l)
    nb,nc,nl=pol.degree_list()
    den=int((center[2]-radius).q)
    den=den*int((center[2]+radius).q)
    a=int((center[2]-radius)*den)
    delta=int(2*radius*den)
    assert R(a,den)==center[2]-radius and R(delta,den)==2*radius
    mat=[[sum(comb(k,i)*a**(k-i)*delta**i*den**(nl-k)
               *comb(j,i)*(factorial(nl)//comb(nl,i))
               for i in range(min(j,k)+1)) for k in range(nl+1)]
            for j in range(nl+1)]
    ps=[[[0]*(nc+1) for _ in range(nb+1)] for _ in range(nl+1)]
    for (i,j,k),co in pol.terms():
        assert co.is_integer
        for z in range(nl+1): ps[z][i][j]+=int(co)*mat[z][k]
    return ps

def bern(poly):
    def axis(v):
        n=len(v)-1
        return [sum(v[i]*comb(j,i)*(factorial(n)//comb(n,i))
                    for i in range(j+1)) for j in range(n+1)]
    return [list(map(list,zip(*(axis(line) for line in zip(*(axis(row)
                                                         for row in a))))))
            for a in bern_lam(poly)]

def divide_line(v):
    # de Casteljau subdivision at 1/2. Each line gains factor 2^n.
    left,right=[],[]
    for i in range(len(v)-1,-1,-1):
        left.append(v[0]<<i)
        right.append(v[-1]<<i)
        v=[a+b for a,b in zip(v,v[1:])]
    return left,right[::-1]

def split(p,axis):
    ret=[[],[]]
    for mat in p:
        rows=mat if axis==1 else list(zip(*mat))
        for j,child in enumerate(zip(*(divide_line(row) for row in rows))):
            ret[j].append(child if axis==1 else list(zip(*child)))
    return ret

def nonneg(p):
    return all(t>=0 for a in p for line in a for t in line)

def proof_high():
    gate=S.cancel((1-2*l)*(s*(2+c)-u))
    bb,bc,cc=P.diff(b,2),P.diff(b,c),P.diff(c,2)
    # A dyadic rectangle containing the root, for the convexity proof.
    # [113/128,115/128] x [14/128,17/128].
    lo=(113,14)
    hi=(115,17)
    for i in range(2):
        assert R(lo[i],128)<center[i]-radius<center[i]+radius<R(hi[i],128)
    for expr in [bb,bb*cc-bc**2]:
        pol=S.Poly(expr,b,c,l)
        nb,nc,nl=pol.degree_list()
        repl={b:lo[0]+(hi[0]-lo[0])*b, c:lo[1]+(hi[1]-lo[1])*c}
        loc=sum(a*repl[b]**i*repl[c]**j*l**k*128**(nb+nc-i-j)
                for (i,j,k),a in pol.terms())
        assert nonneg(bern(loc))
        assert S.Poly(loc,b,c,l).eval({b:R(1,2),c:R(1,2),l:center[2]})>0
    counts=Counter()
    def cover(i,j,n,p,g):
        if i+1<=j:
            counts['order']+=1
        elif nonneg(p):
            counts['Bernstein']+=1
        elif nonneg(g):
            counts['gate']+=1
        elif (i*128>=lo[0]*n and (i+1)*128<=hi[0]*n and
              j*128>=lo[1]*n and (j+1)*128<=hi[1]*n):
            counts['convex']+=1
        else:
            assert n<2**22,(i,j,n)
            for k,(p1,g1) in enumerate(zip(split(p,0),split(g,0))):
                for z,(p2,g2) in enumerate(zip(split(p1,1),split(g1,1))):
                    cover(2*i+k,2*j+z,2*n,p2,g2)
    cover(0,0,1,bern(P),bern(gate))
    print("Upper certificate on the high branch:",dict(counts))

def proof_low():
    x,y,z=S.symbols('x y z')
    r=[3*(x+y+z),3*x+2*y+3*z,3*x+2*y+2*z]
    i,j,k=r
    T=l*(i*i+j*j+k*k+i*j+j*k+k*i)
    G=[(2-3*l)*(v*sum(r)-r[(a+1)%3]*r[a-1])+T
       for a,v in enumerate(r)]
    low=3*S.prod(G)-4*sum(v*v*G[(a+1)%3]*G[a-1] for a,v in enumerate(r))
    pol=S.Poly(low,x,y,z)
    assert len(pol.terms())==25
    for _,coeff in pol.terms():
        co=S.Poly(coeff,l)
        lower=sum(a*(R(286,1000) if a>0 else R(287,1000))**e
                  for (e,),a in co.terms())
        assert lower>0
    print("Low branch: 25 nonzero positive coefficients.")

if __name__=='__main__':
    proof_root()
    proof_primal()
    proof_low()
    proof_high()
