"""Certificate for four-spin-readout.tex. Run without -O, python-flint 0.9.0."""
from itertools import product, combinations_with_replacement
from flint import arb, arb_mat, arb_poly, ctx

if not __debug__:
    raise RuntimeError("Assertions are required.")
ctx.prec = 192
L, U, V = arb(2).log(), arb(3).zeta(), arb(5).zeta()
a = (4*L-1)/3
b = (1-16*L)/3+3*U
c = -(2-72*L+148*U-112*L*U-36*U*U-125*V+200*L*V)/6
h = (2-120*L+338*U-200*L*U-72*U**2-325*V+400*L*V)/30
g = (12-320*L+928*U-640*U*L-252*U**2-950*V+1400*V*L)/60
B = (2+40*L-182*U+80*L*U+18*U**2+175*V-100*L*V)/30
assert (a-c+2*(B-h)+10*U-25*V/2).abs_upper() < arb('1e-48')
assert a*c>b*b and min(g-a*a,h,a,c)>0 and a+c+h<1
order = tuple(product((1,-1), repeat=2))
I = range(4)

def table(t):
    G = h+(g-h)*t*t
    return arb_mat([[(1+(u+v)*a*t+u*v*G+y*z*(a+(u+v)*b*t+u*v*c))/16
                     for v,z in order] for u,y in order])

def good(t):
    G = h+(g-h)*t*t
    F = 1+G+a+c
    if not (G<1 and (1+G)*F-4*a*b*t*t-4*G>0 and G>a*a*t*t
            and F-2*(a+b)*t>0):
        return False
    plus, minus = (F+2*(a+b)*t).sqrt(), (F-2*(a+b)*t).sqrt()
    if not ((1+G-2*a*t)*plus > (1-G)*minus
            and (1+G+2*a*t)*minus > (1-G)*plus):
        return False
    P = table(t)
    if not all(v>0 for v in P.entries()):
        return False
    for j in I:
        sides = [P[i,j].sqrt() for i in I]
        if not all(sum(sides[:i]+sides[i+1:])>sides[i] for i in I):
            return False
    return True

def cover(i=0, n=1):
    # Ball containing the closed interval [i/n,(i+1)/n].
    if good(arb(2*i+1,1)/(2*n)):
        return 1
    assert n<2**18
    return cover(2*i,2*n)+cover(2*i+1,2*n)

def angle():
    x = arb_poly([0,1])
    G = h+x*(g-h)
    F = 1+G+a+c
    Y = (1+G)*F-4*a*b*x-4*G
    p = Y**2-(1-G)**2*(F**2-4*(a+b)**2*x)
    assert p[4].contains(0)  # The fourth-degree terms cancel symbolically.
    p = arb_poly([p[j] for j in range(4)])
    assert p[2]<0 and p[3]>0 and 2*p[2]+6*p[3]<0
    assert p[1]+2*p[2]+3*p[3]>0 and p[0]<0 and p(1)>0
    lo,hi = arb('0.38373479159785372334'),arb('0.38373479159785372335')
    assert p(lo**2)<0 and p(hi**2)>0
    print('closed intervals',cover(),'angle in degrees',lo.union(hi).acos()*180/arb.pi())

def M(i,j,k):
    X = arb_mat(4,4)
    X[i,i] = 1
    X[j,k] -= arb(1)/2
    X[k,j] -= arb(1)/2
    return X

def minors(A):
    return [arb_mat([[A[i,j] for j in range(d)] for i in range(d)]).det()
            for d in range(1,5)]

def radius(T):
    J = M(0,0,2)
    d,u,v = [(T-z*J).det() for z in (0,1,-1)]
    L0,H0 = (u-v)/2,(u+v)/2-d
    assert H0<0 and L0<0 and d>0
    z = 2*d/((L0**2-4*d*H0).sqrt()-L0)
    assert arb('.04277907316200733212')<z<arb('.04277907316200733214')
    for i in I:
        for j,k in combinations_with_replacement(I,2):
            Y = M(i,j,k)
            if {j,k}=={i,i^2}:
                # The table at t=0 depends only on the XOR of the indices.
                assert all((J[a^i,b^i]-Y[a,b]).is_zero() for a,b in product(I,repeat=2))
            else:
                assert all(w>0 for w in minors(T-z*Y))
    Q = T-z*J
    assert all(w>0 for w in Q.entries())
    assert all(w>0 for w in minors(Q)[:3])
    S = arb_mat([[Q[i,j] for j in (1,2,3)] for i in (1,2,3)])
    assert S.det()>0
    x,y,w = S.solve(arb_mat([[Q[i,0]] for i in (1,2,3)])).entries()
    assert y>0 and w>0 and x+y/10>0 and all(Q[2,k]-Q[1,k]/10>0 for k in I)
    print('TV distance',z)
    return z

def removals(p,d):
    for mask in product((0,1),repeat=4):
        r = [v*m for v,m in zip(p,mask)]
        left = d-sum(r)
        if left<0:
            continue
        assert left>0
        yield r
        for i in I:
            if mask[i] or left>p[i]:
                continue
            assert left<p[i]
            yield [v if i!=j else left for j,v in enumerate(r)]

W = ((1,-1,1,-1),(1,-1,-1,1),(1,1,-1,-1))

def robust(p,d,s,weights,cap):
    assert sum(weights)==100 and min(weights)>0
    w = [arb(i)/100 for i in weights]
    top, count = arb(0), 0
    for r in removals(p,d):
        for i in range(5):
            q = [p[j]-r[j]+(d if i==j else 0) for j in I]
            total = sum(q)
            assert total>0
            norm2 = s*s*sum((sum(t*x for t,x in zip(row,q))/total)**2/y
                            for row,y in zip(W,w))
            assert norm2<cap
            top = top.max(norm2)
            count += 1
    print('scale',s,'vertex pairs',count,'max squared length',top)

if __name__=='__main__':
    angle()
    T = table(arb(0))
    z = radius(T)
    row = [T[0,j] for j in I]
    robust(row,z,arb('0.59'),(46,27,27),arb('.984703'))
    robust(row,arb('.0026'),arb(1),(61,21,18),arb('.998055'))
