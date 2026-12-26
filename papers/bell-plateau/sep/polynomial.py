"""Gram certificates for the separable upper bounds.
All polynomial coefficients enclose exact algebraic numbers. No SDP solver is required.
"""
from itertools import combinations_with_replacement as cwr
from collections import defaultdict
from domain import *

def positive(A):
    """Strict pivot test on a symmetric matrix, with outward rounding."""
    while A:
        assert A[0][0].bounds()[0]>0
        r = A[0][0].inv()
        A = [[A[i][j] - A[i][0]*A[0][j]*r for j in range(1,len(A))]
             for i in range(1,len(A))]


def diagonal(d):
    return [[v if j==i else zero for j in range(len(d))] for i,v in enumerate(d)]


def data():
    m,box,r = check()
    a,b,K = box
    V = bases()
    xi = [mm(v,[[y] for y in adjcol(f,3)]) for v,f in zip(V,pencils(m,a,b,K))]
    raw = [[xi[i][k][0] for i in range(2)] for k in range(8)]
    weights = [p/sum(x[0]*x[0] for x in u) for p,u in zip([r,one-r],xi)]
    assert min(x.bounds()[0] for x in weights)>0
    R = [[z for j in range(4) for z in raw[2*j+i]] for i in range(2)]
    W = diagonal(weights*4)
    RW = mm(R,W)
    D = mm(RW,tr(R))
    T = mm(mm(tr(RW),[[0,1],[-1,0]]),RW)
    assert D[0][0].bounds()[0]>0 and det(D).bounds()[0]>frac("0.1764").h
    # Additional form on the orthogonal complement of the two rows.
    H = [[TM([int(u)*(S//10**10)]) for u in row.split()]
         for row in (DIR/"additional.txt").read_text().splitlines()]
    assert len(H)==8 and all(len(row)==8 for row in H)
    assert all((H[i][j]+H[j][i]).mag()==0 for i,j in product(range(8),repeat=2))
    Winv = diagonal([one/x for x in weights*4])
    positive(diff(times(frac(".1764"),W),mm(mm(H,Winv),tr(H))))
    Dinv = times(one/det(D),tr([adjcol(D,i)for i in range(2)]))
    P = diff(diagonal([one]*8),mm(tr(RW),mm(Dinv,R)))
    T = diff(T,times(-1,mm(mm(P,H),tr(P))))
    # These are the two reshaped unnormalized output columns per shear.
    # The actual central map has the omitted factor (m^2+1)^(-3/2).
    A = scale_rows(columns(m,b,-b),a)
    L = times((m*m+1).inv()**3/K,mm(tr(A),raw))
    C = [raw]
    for db,de in ((1,-1),(1,1)):
        H = diff(scale_rows(columns(m,b+db,-b+de),a),A)
        C.append(mm(H,L))
    return D,weights*4,T,C


# An ordinary real polynomial uses exponents (t,x,y,z0,z1,z2,z3,z4).
origin=(0,)*8

def atom(i):
    return tuple(int(k==i) for k in range(8))


def mono(a,b):
    return tuple(i+j for i,j in zip(a,b))


def add(*p):
    q=defaultdict(lambda:zero)
    for a in p:
        for k,z in a.items():q[k]=q[k]+z
    return {e:v for e,v in q.items() if v.mag()}


def scale(a,c):
    return {k:z*c for k,z in a.items()}


def prod(a,b):
    q=defaultdict(lambda:zero)
    for e,y in a.items():
        for f,z in b.items():
            k=mono(e,f)
            q[k]=q[k]+y*z
    return dict(q)


def linear(i,sgn=1):
    return {atom(i):const(sgn)}


def cmul(a,b):
    r,s=a
    u,v=b
    return add(prod(r,u),scale(prod(s,v),-1)),add(prod(r,v),prod(s,u))


def polynomial():
    D,w,T,C = data()
    print("Alternating extension certified.",flush=True)
    # The five real coordinates multiply the base, two real and two imaginary shears.
    A = [[(add({origin:one},linear(0)),{}),(linear(1),linear(2))],
         [(linear(1),linear(2,-1)),(add({origin:one},linear(0,-1)),{})]]
    tensor = [[cmul(A[i//2][j//2],A[i%2][j%2])for j in range(4)]for i in range(4)]
    R = []
    for c in range(2):
        row=[]
        for i,q in product(range(4),range(2)):
            u,v={},{}
            for j in range(4):
                z=[s[2*j+c][q]for s in C]
                x = ({atom(i+3):a for i,a in enumerate(z)},
                     {atom(i+5):z[i]for i in (1,2)})
                r0,r1=cmul(tensor[i][j],x)
                u=add(u,r0)
                v=add(v,r1)
            row.append((u,v))
        R.append(row)
    parts=[]
    for i,j,k in product(range(2),range(2),range(8)):
        u,v=R[i][k]
        x,y=R[j][k]
        parts.append(scale(add(prod(u,x),prod(v,y)),D[i][j]*w[k]))
    for i,j in product(range(8),repeat=2):
        u,v=R[0][i]
        x,y=R[1][j]
        parts.append(scale(add(prod(u,x),scale(prod(v,y),-1)),2*T[i][j]))
    ball={origin:one,**{mono(atom(i),atom(i)):-one for i in range(3)}}
    sub=prod(linear(3),ball)
    parts.append(scale(prod(sub,sub),-1))
    return add(*parts)


def basis(d):
    # A permutation of all monomials z_i t^a x^b y^c with a+b+c<=d except z_0.
    exps=[tuple(u.count(i)for i in range(1,4)) for u in cwr(range(4),d)]
    parity=(0,0,1,3,2)
    return [[e+atom(i+3)[3:] for e in exps for i in range(5)
             if ((e[1]%2+2*(e[2]%2))^parity[i])==j and (i or sum(e))]
            for j in range(4)]
