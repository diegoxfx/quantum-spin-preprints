"""Tests the radii, orbit bounds and tilted families. Requires SymPy."""
if not __debug__:
    raise RuntimeError("This certificate requires enabled assertions.")
from math import isqrt
from check_sep import success, data, dot, prod, F
k=F(81,100)
r0=F(86,100)
steps=128
da=(1-k)/steps
z=r0
for j in range(steps):
    a=k+j*da
    d=(a*a-k*k)*(1-k*k)
    b=F(isqrt(d.numerator*10**12//d.denominator),10**6)
    assert b>=0 and b*b<=d
    lam=2*k*k/(a-k*k+b)
    C=a+(1-a)*lam
    z*=1+da/C
assert z>F(1001,1000)
print('Euler', z*10**6//1)
radii=(r0,F(9,10),r0,F(9,10))
coefficient=k/prod(radii)
for arr,num in data["succ"]:
    G=success(arr)
    active=[(X[1],X[2 if j<3 else 3]) for j,X in enumerate(G)]
    m=[(dot(x,x)+dot(y,y))/2 for x,y in active]
    z=[dot(x,y) for x,y in active]
    assert all(abs(t)<=r*s for r,s,t in zip(radii,m,z))
    diamond=prod(m)-min(radii)*prod(z)/prod(radii)
    assert diamond>F(2069,1000)
    value=prod(m)-coefficient*prod(z)
    print('leaf',value*10**6//1)
    assert value>F(201,100)
print("LOCC continuous orbits OK")


# Mixed prices at radius 0.21 and the polynomial for the tilted pairs.
r=F(21,100)
k=F(15,100)
d=(1-k)/256
z=r
for j in range(256):
    a=k+j*d
    q=(a*a-k*k)*(1-k*k)
    low=F(isqrt(q.numerator*10**12//q.denominator),10**6)
    assert low>=0 and low*low<=q
    C=a+d+(1-a)*2*k*k/(a-k*k+low)
    z*=1+d/C
print('radius check', z*10**6//1)
assert z>1
assert k/(r*r)>F(17,5)
assert 2*r*r<F(9,100)
from sympy import symbols
t=symbols('t')
v=1-t
P=2*v*v*(1+F(17,10)*t)
Y=1+v**4
D=(1+v)**2/2
A=(P**2*Y-D**3).expand()
coeff=[640,-6816,20736,-29292,9900,34207,-59712,43776,-15776,2312]
assert (A-t*sum(v*t**i for i,v in enumerate(coeff))/200).expand()==0
assert 640-6816*F(9,100)-29292*F(9,100)**3-59712*F(9,100)**6-15776*F(9,100)**8>0
print("OK")


assert 20736-29292*F(11,100)>17400
assert 6816>34800*F(11,100)
assert 640-6816*F(11,100)+17400*F(11,100)**2>100
assert 59712*F(11,100)**6+15776*F(11,100)**8<1
# Joint certificates at radius 0.23.
r=F(23,100)
k=F(16,100)
d=(1-k)/256
reach=r
for j in range(256):
    a=k+j*d
    q=(a*a-k*k)*(1-k*k)
    low=F(isqrt(q.numerator*10**12//q.denominator),10**6)
    assert low>=0 and low*low<=q
    C=a+d+(1-a)*2*k*k/(a-k*k+low)
    reach*=1+d/C
print('Euler',reach*10**6//1)
assert reach>1
assert k/r**2>3 and 1/r>F(17,5)
def norm(x):
    return dot(x,x)
def active(Y):
    return [Y[i] for i in (0,2,1)]
def test(A,B,C,D):
    g=(norm(A[0])+norm(A[1]))/2
    s=(norm(B[0])+norm(B[1]))/2
    x=dot(A[0],A[1])
    y=dot(B[0],B[1])
    assert abs(x)<=r*g and abs(y)<=r*s
    f=tuple(a-b for a,b in zip(D[0],D[2]))
    V=norm(C[0])*norm(f)/2
    P=(g*s-k*x*y/r**2)*V
    Pdiamond=(g*s-x*y/r)*V
    pairs=[(A[1],A[2]),(B[1],B[2]),(C[1],C[2]),(D[1],D[3])]
    Y=(prod(norm(u) for u,v in pairs)+prod(norm(v) for u,v in pairs)-2*prod(dot(u,v) for u,v in pairs))/2
    print('P disc, W^3 diamond',P*10**6//1,(Pdiamond**2*Y)*10**6//1)
    assert P>F(201,100)
    assert Pdiamond**2*Y>F(201,100)**3
for arr,num in data['succ']:
    A,B,C,D=success(arr)
    test(A,B,C,D)
    test(active(C),active(B),active(A),D[2:]+D[:2])
print("OK")
