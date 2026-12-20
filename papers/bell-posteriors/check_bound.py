"""Exact checks for the posterior bound on local crossing. Python 3.10+, no -O."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Enable Python assertions (run without -O)")

a,invB,theta,b2,tr=map(F,('.083735','1.233605','.48355','.8547','.11101'))
BR=1/invB
bR=tr/(2*BR)
lam=a+bR
h1=a/(1-theta)+bR/(1-tr)
delta=1-lam/h1
d=delta+F('.0000001')
gam=(2-invB-a/(1-theta)+bR/(1-tr))/4
alpha=1/(1-d)
frac=lam/delta
assert 0<a and 0<bR<=a and 0<tr<=theta<=F(1,2)
assert gam-a/(2*theta)>=a and gam>0
assert 1/BR==2-4*gam-a/(1-theta)+bR/(1-tr)
assert 2-4*gam+4*bR/(1-tr)-invB/(1-tr)==h1
assert lam<delta<d<1 and lam/(1-delta)==h1
assert (a*theta+bR*tr)*(1-frac)>=lam**2
assert 1-2*gam-bR*3/(1+3*tr)>=a/(1-theta)+2*bR
p,r0,K=map(F,('.297799','.44','.90767'))
L=1-2*p
bs=p/L
C4=alpha*(1+bs)**2-b2*b2
# Positive corrections in the real-variable product.
rbar=(a*tr+bR*theta)/lam
omega=theta+tr-lam/(1-frac)
chi=lam*rbar/(1-frac)-theta*tr
eta=omega-rbar
f=list(map(F,['1.00000000','0.05414864','0.03727965','0.01344776','0.00519279','0.00198692','0.00076116','0.00029154','0.00011167','0.00004277','0.00001638','0.00000627','0.00000240','0.00000092','0.00000035','0.00000013','0.00000005']))
assert omega>0 and chi>0 and omega+chi<1 and eta>=0
assert eta>=f[1] and min(f)>0
cc=[F(1),eta]
for val in f[2:]:
    cc.append(omega*cc[-1]+chi*cc[-2])
    assert cc[-1]>=val
inc=sum(2*w/(i+2) for i,w in enumerate(f) if i>0)
CQ=C4-b2*b2*inc
extra=4*lam*b2*b2*inc/gam
four=4*lam*C4/gam
assert C4>CQ>0
# Basic polynomial operations, coefficients in increasing order.
from math import comb
def P(*c):return tuple(map(F,c))
one=P(1)
def add(x,y):
    return tuple((x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0)
                 for i in range(max(len(x),len(y))))
def scale(x,k):return tuple(a*k for a in x)
def sub(x,y):return add(x,scale(y,-1))
def mul(x,*ys):
    for y in ys:
        z=[F(0)]*(len(x)+len(y)-1)
        for i,a in enumerate(x):
            for j,b in enumerate(y):z[i+j]+=a*b
        x=tuple(z)
    return x
def der(x):return tuple(i*x[i] for i in range(1,len(x))) or P(0)
def bernstein(poly,lo,hi,strict=False):
    n=len(poly)-1
    # coefficients after x=lo+(hi-lo)y
    c=[(hi-lo)**k*sum(poly[j]*comb(j,k)*lo**(j-k) for j in range(k,n+1))
       for k in range(n+1)]
    b=[sum(c[k]*F(comb(j,k),comb(n,k)) for k in range(j+1)) for j in range(n+1)]
    def check(b,depth):
        if min(b)>=0 and (not strict or (b[0]>0 and b[-1]>0)):return 1
        if depth>=14 or max(b)<0:raise ValueError("Polynomial sign failure",float(min(b)),float(max(b)))
        x=[b[0]];y=[b[-1]]
        while len(b)>1:
            b=[(p+q)/2 for p,q in zip(b,b[1:])]
            x.append(b[0]);y.append(b[-1])
        return check(x,depth+1)+check(y[::-1],depth+1)
    return check(b,0)
def mixed_phase():
    # (1+l(s)+r(s))*BR*g(s)*(1+tr*g(s)/(s*(1-tr)^2)) >= 1
    s=P(0,1)
    one=P(1)
    g=P(1,-tr)
    gL=P(1,-theta)
    z=add(mul(gL,g),mul(s,add(scale(g,a),scale(gL,bR))))
    return bernstein(sub(scale(mul(z,add(s,scale(g,tr/(1-tr)**2))),BR),mul(gL,s)),F(0),F(1))
print("Phase checks:",mixed_phase())
# Lower bound on the minimum projection cost on a product vector.
x=P(0,1)
x2=mul(x,x)
def beta(t):
    h=P(0)
    for a in reversed(P(1,'0.49094452','0.32675815','0.08734903','-0.06756807','0.99132366','-0.02639332','-1.68829485','-0.89184246','2.02657025','2.92251113','-3.50813002')):
        h=add(P(a),mul(h,t))
    return mul(sub(one,t),h)
def data(t):
    g=sub(one,scale(t,tr))
    gt=sub(one,scale(t,theta))
    D=scale(mul(g,gt),gam)
    q=mul(gt,add(scale(g,1-gam),scale(t,bR)))
    m=add(q,scale(mul(g,t),a))
    return D,q,m # q and m have common denominator D
D,q,m=data(sub(one,x2)) # x is sqrt(1-r^2)
den=add(sub(m,D),mul(x,sub(q,D)))
assert min(gam,1-gam,1-tr,1-theta)>0
poly=sub(mul(sub(one,beta(sub(one,x2))),D,den),mul(m,D))
poly=add(poly,scale(mul(x2,sub(mul(add(m,D),add(m,D)),mul(sub(q,D),sub(q,D)))),F(1,4)))
print("Projection, first branch:",bernstein(poly,F('.345'),F(1)))
cut=F('.938')
assert 1-F('.345')**2>=cut**2
q1=(1-gam+bR/(1-tr))/gam
m1=q1+a/((1-theta)*gam)
assert (1+m1)*(1-cut)/2+(q1-1)*F('.345')/2<=1
D,q,m=data(x2)
B=beta(x2)
print("Projection, second branch:",bernstein(sub(mul(add(D,m),sub(one,x)),scale(mul(B,D),2)),cut,F(1)))

# Recovery and terminal envelope
M=scale(der(B),-1);G=mul(M,sub(one,x))
A0=sub(one,B)
print("Monotonicity:",bernstein(M,F(0),F(1)))
# g=1/sqrt(mu) is convex, ensuring the sharper recovery estimate.
conv=sub(scale(mul(der(M),der(M)),3),scale(mul(M,der(der(M))),2))
print("Convexity sign:",bernstein(conv,F(0),F(1)))
assert B[0]==1 and sum(B)==0 and M[1]>0
assert M[0]==0 and sum(M)>0
print("mu/r:",bernstein(M[1:],F(0),F(1),strict=True))
C=mul(G,x);R=add(A0,C)
print("Beta slack at r0:",bernstein(sub(A0,P('.10')),r0,F(1)))
print("C/A:",bernstein(sub(scale(A0,F('1.25')),C),r0,F(1)))
print("Slope bound:",bernstein(sub(scale(R,F('.8')),mul(G,sub(one,x))),r0,F(1)))
print("Gain bound:",bernstein(sub(scale(R,F('.2')),mul(A0,C)),r0,F(1)))
print("Small z:",bernstein(sub(scale(x2,F('.53')),A0),F(0),F('.2')))
assert F('.53')*F('1.25')**2/(F('2.25')*F('2.03'))<=F('.19')
assert F('.53')*F('.2')**2/F('.10')<=F('.22')
def primitive(poly):
    nonconstant=[c/(i+1) for i,c in enumerate(poly)]
    return tuple([-sum(c*r0**(i+1) for i,c in enumerate(nonconstant))]+nonconstant)
# All visit parameters are exact, and the two weights are polynomials.
u=scale(P(-r0,1),1/(1-r0))
def change(poly):
    y=P(0)
    for a0 in reversed(poly):
        y=add(P(a0),mul(y,u))
    return y
T=change(P('0.61728690','2.01237796','-38.02034637','478.61660884','-3158.15723747','11882.55182277','-25856.23291583','31798.16879947','-20436.30271218','5328.22605409'))
E0=change(P('0.00968692','-0.92034224','30.77028101','-449.83614983','3372.35507765','-13938.28784863','32536.89485463','-42175.93289153','28235.45612053','-7604.75204077'))
print("T weight:",bernstein(T,r0,F(1)))
print("E weight:",bernstein(E0,r0,F(1)))
E=mul(x,E0)
bp=F('.685')
Delta=sub(one,x)
J0=scale(primitive(mul(Delta,E0)),1/(2*bp**2))
J1=sum(J0)
Rev=sub(P(J1),J0)
Z0=primitive(T);Z1=primitive(mul(T,x))
Y0=primitive(E);Y1=primitive(mul(E,x))
S=sum(Z0)-sum(Z1)+sum(Y0)-sum(Y1)
H=K+S+4*lam*CQ/gam
expense=J1*((2*bp**2+1)*L-4*bp*p+p/4)
# Pv is the rational lower bound on the diagonal recovery for beta_v.
Qv=add(mul(x,P(3,-2)),scale(Delta,F('.2')))
Pv=add(mul(sub(one,x2),Qv),scale(mul(x2,x,Delta),2))
Proj=scale(mul(J0,Pv),F(1,16)) # divide by Qv
# Qv=r(3-2r)+.2(1-r)>0. Check Pv/Qv<=1, and gain<=2*r^2*Pv/Qv.
print("Auxiliary diagonal cap:",bernstein(sub(Qv,Pv),r0,F(1)))
print("Auxiliary gain ratio:",bernstein(sub(Pv,mul(x,Delta)),r0,F(1)))
print("Max contribution of new recovery:",bernstein(sub(scale(Qv,F('.02')),Proj),r0,F(1)))
U=add(Proj,mul(Qv,add(add(Z1,Y1),scale(Rev,F(1,8)))))
V=add(scale(Proj,F('2.4')),mul(Qv,add(Z0,scale(Y0,2))))
W=add(Proj,mul(Qv,add(Y0,scale(Rev,2*bp**2+4*bp+F('.875')))))
# Original envelope A_*,D_* with common denominator Den
Den=mul(R,R)
A=add(mul(B,Den),mul(C,A0,R))
D=add(scale(A,2),mul(G,Delta,A0,A0))
R2=add(scale(A0,F('.945')),C)
RR=mul(R,R2)
ZD=mul(Den,Qv)
Const=add(mul(A,Qv),mul(sub(U,scale(Qv,K)),Den))
Linear=add(mul(D,Qv),mul(V,Den))
# Quadratic coefficient, denominator ZD*RR, including integrated W and sharp recovery.
z0=F('.065')
Qa=add(add(scale(ZD,H-four*z0*z0),mul(W,Den)),mul(sub(D,A),Qv))
Qb=add(scale(mul(G,Delta,G,Delta,A0,A0,R2),F(10,9)),scale(mul(C,C,Den),F('.52')))
Quadratic=sub(mul(Qa,RR),mul(Qb,Qv))
slope=F('2.04')
print("Max slope:",bernstein(sub(scale(ZD,slope),Linear),r0,F(1)))
print("Small z, 2:",bernstein(sub(scale(x2,F('.52')),A0),F(0),F('.1')))
assert F('.52')*F('.1')**2/F('.10')<=F('.055')
assert F('.52')*F('1.25')**2/(F('2.25')*F('2.195'))<=F('.19')
assert H-four*z0*z0-F('.19')>0
print("Quadratic max:",bernstein(sub(scale(mul(ZD,RR),F('17.5')),Quadratic),r0,F(1)))
print("Discriminant:",bernstein(sub(scale(mul(Quadratic,Const),4),mul(Linear,Linear,RR)),r0,F(1)))
steep=sub(Quadratic,scale(mul(ZD,RR),four*(2*F('.1')**2-z0*z0)))
print("Derivative min:",bernstein(sub(scale(steep,2*z0),mul(Linear,RR)),r0,F(1)))
assert 2*F('.1')*(H-F('.19')-2*four*F('.2')**2)>slope
assert slope/35<F('.1')
assert slope**2/70-slope*F('.1')+(H-F('.19')-four*F('.1')**2)*F('.1')**2>0
assert F('.2')*(F('.2')*(H-four*F('.32')**2)-slope) > F('.2')*F('.6')+F('.02')
# Above z=.32 use concavity in w=z^2.
assert sum(2*(i+1)*v for i,v in enumerate(f) if i>0)*4*lam*b2*b2/gam<2*four
assert (H-four*F('.32')**2)*F('.32')**2>K+S
assert H-four+extra==K+S
lower=gam/4*(K-H*L-expense)
upper=L+gam*p-2*p*p/L+2*L*(1-frac)*(b2-bs)**2-2*lam*alpha*bs*(1-p)
print("H,S,J1:",float(H),float(S),float(J1))
print("lower, upper, gap:",float(lower),float(upper),float(lower-upper))
assert lower-upper>F('.00000001')
print("Excluded probability:",p)
