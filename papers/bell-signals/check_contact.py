"""Exact certification of the stationary four parameters and global contact."""
from fractions import Fraction as Q
from math import comb
import sympy as S
b,l,w,z=vars_=S.symbols('b l w z')
half=S.Rational(1,2)
R=w*w*(half-z*z)
g=z-w*z*(1-z)
f=w*w*(l/2-(l+2*b-1)*z*z+w*w*z*z*(1-z*z)/2-(b-g)**2)
F=b*b+f+R*(b*b-2*b+half-l)
eqs=S.Matrix([F,F.diff(b),f.diff(w),f.diff(z)])
center = tuple(map(S.Rational,['.749562591519706274587745','1.269943114144481693922927','.942033566235372323809884','.272785143380929256846125']))
radius = (S.Rational(1,10**22),)*4
def coeffs(f,cen,rad):
    vv=S.Poly(f,*vars_)
    for j in range(len(vars_)):
        vv=S.Poly(vv.as_expr().subs({vars_[j]:cen[j]+vars_[j]*rad[j]}),*vars_)
    return vv.terms()

def bounds(f,cen=center,rad=radius):
    p=coeffs(f,cen,rad)
    a=sum(x for t,x in p if not sum(t))
    b=sum(abs(x) for t,x in p if sum(t))
    return a-b,a+b

jac=eqs.jacobian(vars_).subs(dict(zip(vars_,center)))
newt=S.Matrix(vars_)-S.Matrix(center)-jac.inv()*eqs
for h in newt:
    p=coeffs(h,center,radius)
    assert sum(abs(x) for t,x in p)<radius[0]
    assert sum(abs(x)*sum(t) for t,x in p)<radius[0]
print('Newton map is a contraction of the closed box into its interior')
r0,r1=bounds(R)
p0,p1=(1-r1)/(1+r1),(1-r0)/(1+r0)
assert Q(45171738256050767601,10**20)<p0<=p1<Q(45171738256050767602,10**20)
assert bounds(w*w/(1+r1))[0]>S.Rational(64,100)
d0=S.Rational('.082938008')
assert bounds(f)[0]>d0
assert bounds(b*b+f-l*R+(R**2-w**4/4)/2)[1]<S.Rational('.14')
print('p interval',float(p0),float(p1))
mid=(center[0],center[1],S.Rational('.942'),S.Rational('.273'))
rad=(radius[0],radius[1],S.Rational('.01'),S.Rational('.01'))
assert bounds(f.diff(w,w),mid,rad)[1]<0
det=f.diff(w,w)*f.diff(z,z)-f.diff(w,z)**2
print("min det",float(bounds(det,mid,rad)[0]))
assert bounds(det,mid,rad)[0]>0
# Everywhere on [0,1] x [0,1/2], f decreases with b and increases with l.
U=S.Poly(d0-f.subs({b:center[0]-radius[0],l:center[1]+radius[1]}),w,z)
n=4
assert U.degree(w)==U.degree(z)==n
C = [[Q(U.nth(i,j))/2**j for j in range(n+1)] for i in range(n+1)]
A = [[0]*(n+1) for _ in range(n+1)]
for i in range(n+1):
    for j in range(n+1):
        A[i][j] = sum(C[p][q] * Q(comb(i,p)*comb(j,q),comb(n,p)*comb(n,q))
                       for p in range(i+1) for q in range(j+1))
def halves(X):
    L,R=[],[]
    for row in X:
        a=[row[0]]
        r=[row[-1]]
        for _ in range(n):
            row=[(u+v)/2 for u,v in zip(row,row[1:])]
            a.append(row[0])
            r.append(row[-1])
        L.append(a)
        R.append(r[::-1])
    return L,R
def cert(X, depth=0, w0=Q(0), z0=Q(0)):
    length=Q(1,2**depth)
    if min(map(min,X))>=0:
        return 1,0,depth
    if (Q('.932')<=w0 and w0+length<=Q('.952') and
        Q('.263')<=z0 and z0+length/2<=Q('.283')):
        return 0,1,depth
    assert depth<18
    cc = [cert(list(zip(*Z)),depth+1,w0+i*length/2,z0+j*length/4)
          for j,Y in enumerate(halves(X))
          for i,Z in enumerate(halves(list(zip(*Y))))]
    return sum(i for i,_,_ in cc),sum(j for _,j,_ in cc),max(k for _,_,k in cc)
print('outer boxes / inner boxes / max depth',cert(A))
