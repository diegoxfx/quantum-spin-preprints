"""Rational certificate for t=5/12. Python 3.10+, stdlib."""
from fractions import Fraction as Q
from math import comb, lcm
from itertools import combinations_with_replacement

pairs = list(combinations_with_replacement(range(3), 2))
# Coefficients of (1-(1-2e/r)^2 (1-qe)^4)/e - 1
def lower(r, q, weights=None):
    p = [Q(1)]
    for a in weights or [2/r]*2 + [q]*4:
        p = [x-a*y for x, y in zip(p+[0], [0]+p)]
    p[1] += 1
    return [-v for v in p[1:]]

# Each polynomial has coefficient (i,j) on z^i h^j.
def add(*terms):
    out = {}
    for w, p in terms:
        for ij, v in p.items():
            out[ij] = out.get(ij, 0) + w*v
    return {ij:v for ij,v in out.items() if v}

def mul(p, q):
    out = {}
    for (i,j), x in p.items():
        for (k,l), y in q.items():
            ij = i+k,j+l
            out[ij] = out.get(ij,0) + x*y
    return out

one = {(0,0):1}
def powers(p):
    a = [one]
    for _ in range(5):
        a.append(mul(a[-1],p))
    return a

# Integrate 2m/3 u_i u_j poly(e) from b to 1, e=r/2+(1-3r/2)z+(r/2)hx.
def angular(r,m,b,poly):
    u = [(r/2,r/2), (r/2,-r/2), (1-r,Q(0))]
    moments = [(1-b**j)/Q(j) for j in range(1,len(poly)+3)]
    mats = []
    for i,j in pairs:
        U,V = u[i],u[j]
        out = {}
        for k,t in enumerate(poly):
            for h in range(k+1):
                w = sum(a*c*moments[h+d+f] for d,a in enumerate(U) for f,c in enumerate(V))
                for z in range(k-h+1):
                    a = comb(k,h)*comb(k-h,z)*(r/2)**(k-z)*(1-3*r/2)**z
                    out[z,h] = out.get((z,h),0) + Q(2*m,3)*t*w*a
        mats.append(out)
    return mats

r1,r2 = Q(1,3),Q(5,6)
base = [add((1,a),(1,b)) for a,b in zip(angular(r1,1,-1,lower(r1,4)),
                                         angular(r2,2,-1,lower(r2,Q(12,5))))]
def matrix(b):
    if b == 1:
        return base
    M = [p[0,0] for p in angular(r2,2,b,[1])]
    penalties = [Q(51,100) if (i==2)!=(j==2) else Q(93,500) for i,j in pairs]
    return [add((1,x),(-a*y,one)) for x,y,a in zip(base,M,penalties)]


def half(a,b):
    return tuple((x+y)/2 for x,y in zip(a,b))

def beta(t):
    z,h=t
    return min(Q(1),(1+3*z)/(5*h)) if h else Q(1)

from functools import lru_cache
N=900000
def eigen(z,h):
    return ((1-z+h)/2,(1-z-h)/2,z)

indices=[(i,j) for i in range(6) for j in range(6-i)]
mult=[comb(5,i)*comb(5-i,j) for i,j in indices]
den0=lcm(*(c.denominator for p in base for c in p.values()))
bint=[[int(p.get(ij,0)*den0) for ij in indices] for p in base]

def part(r,m,l,h,a,b,c):
    w=lower(0,0,[a,b,c]*2)
    return [add((1,x),(-1,y)) for x,y in zip(angular(r,m,l,w),angular(r,m,h,w))]
def improved():
    vals=zip(part(r1,1,-1,1,5,4,3),part(r2,2,-1,0,5,Q(7,2),Q(11,4)),part(r2,2,0,1,Q(5,2),Q(21,10),Q(9,5)))
    return [add((1,x),(1,y),(1,z)) for x,y,z in vals]
second=improved()
den1=lcm(*(c.denominator for p in second for c in p.values()))
bint1=[[int(p.get(ij,0)*den1) for ij in indices] for p in second]
def basis(tri):
    use=min(z for z,h in tri)>=Q(1,8) and max(h for z,h in tri)<=Q(1,2)
    table,den=(bint1,den1) if use else (bint,den0)
    scale=lcm(*(a.denominator for row in tri for a in row))
    def linear(v):
        return {(0,0):int(v[0]*scale), (1,0):int(v[1]*scale), (0,1):int(v[2]*scale)}
    Z,H=[powers(linear(v)) for v in zip(*tri)]
    D=powers(linear([1,1,1]))
    ev=[mul(mul(Z[i],H[j]),D[5-i-j]) for i,j in indices]
    ans=[]
    for k,ij in enumerate(indices):
        col=[p.get(ij,0) for p in ev]
        ans.append([sum(x*y for x,y in zip(a,col)) for a in table])
    return ans,den*scale**5

@lru_cache(512)
def penalty(b):
    if b==1:return [Q(0)]*6
    M=[p[0,0] for p in angular(r2,2,b,[1])]
    return [x*(Q(51,100) if (i==2)!=(j==2) else Q(93,500)) for x,(i,j) in zip(M,pairs)]

def block(tri):
    W,den=basis(tri)
    cap=penalty(min(map(beta,tri)))
    ss=[eigen(*v)for v in tri]
    slopes=[1/max(p) for p in zip(*ss)]
    tangents=[1/(1-min(p)) for p in zip(*ss)]
    return W,den,cap,ss,slopes,tangents

def verify(data,choice):
    W,den,cap,ss,slopes,tangents=data
    x,y,z=choice
    if not all(isinstance(i,int) for i in choice) or not (0<=x<=N and y>=0 and z>=0 and y+z<=2*N//9):
        raise ArithmeticError(choice)
    th=Q(x,N)
    w=[Q(0),Q(y,N),Q(z,N)]
    al=Q(13,21)-Q(2,7)*sum(w)
    def correction(s):
        R=[q*(2-q*r)for r,q in zip(s,slopes)]
        T=[q*(2-q*(1-r))for r,q in zip(s,tangents)]
        coeff=[]
        for a,(i,j) in enumerate(pairs):
            v=-(1-th)*cap[a]+al+Q(2,3)+Q(3,2)*(w[i]+w[j])
            if i==j:
                v+=th*(1+R[i])/3+w[i]*(R[i]-5)/2-al
            v+=sum(w[l]*(1+T[l])/2 for l in range(3) if l not in (i,j))
            coeff.append(v)
        for a,(i,j) in enumerate(pairs):
            if i!=j: coeff.append(-(1-th)*cap[a]+th/3-al-w[i]-w[j])
        return coeff
    rows=[correction(s)for s in ss]
    m=(1-th)/den
    k=lcm(m.denominator,*(5*v.denominator for row in rows for v in row))
    f=int(k*m)
    u,v,w0=[[int(a*k/5)for a in row]for row in rows]
    full=[{}for _ in range(6)]
    needs=False
    for (i,j),n,r in zip(indices,mult,W):
        residual=[n*((5-i-j)*a+i*b+j*c)for a,b,c in zip(u,v,w0)]
        a,b,c,d,e,g=[p*f+q for p,q in zip(r,residual)]
        if any(r[ridx]*f+q<0 for ridx,q in zip((1,2,4),residual[6:])):return False
        if min(a,d,g)<0:return False
        for f0,value in zip(full,[a,b,c,d,e,g]):f0[i,j]=value
        if min(a*d-b*b,a*g-c*c,d*g-e*e,a*d*g+2*b*c*e-a*e*e-d*c*c-g*b*b)<0:needs=True
    if needs:
        a,b,c,d,e,g=full
        for x,y,z in [(a,d,b),(a,g,c),(d,g,e)]:
            if min(add((1,mul(x,y)),(-1,mul(z,z))).values(),default=0)<0:return False
        det=add((1,mul(a,mul(d,g))),(2,mul(b,mul(c,e))),(-1,mul(a,mul(e,e))),(-1,mul(d,mul(c,c))),(-1,mul(g,mul(b,b))))
        if min(det.values(),default=0)<0:return False
    return True

def children(tri):
    A,B,C=tri
    a,b,c=half(B,C),half(C,A),half(A,B)
    return [(A,c,b),(B,a,c),(C,b,a),(a,b,c)]

def triangles():
    A,B=(Q(0),Q(1,5)),(Q(2,9),Q(1,3))
    C,D,P=(Q(0),Q(0)),(Q(1,3),Q(0)),(Q(0),Q(1))
    return [(A,B,C),(B,C,D),(P,A,B)]

def certify_tree(tri,it):
    x=next(it)
    if x<0:
        return sum(certify_tree(t,it) for t in children(tri))
    if not verify(block(tri),(x,next(it),next(it))):
        raise ArithmeticError(tri)
    return 1

if __name__=='__main__':
    from pathlib import Path
    from angular import certify
    for case in (0,1): print('angular',case,certify(Q(1,2),Q(5,6),case))
    it=iter(map(int,Path(__file__).with_name('tree512.txt').read_text().split()))
    print('PASS: leaves',[certify_tree(t,it)for t in triangles()])
    if next(it,None) is not None:raise ArithmeticError('unused branch')
