"""No external packages. Verify block identities and isolate the signed threshold."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
S = sorted([5,8,3,7,2,11])
O = S + sorted(set(range(16))-set(S))

def sign(i,j):
    return (-1)**sum(0 != a != b != 0 for a,b in zip(divmod(i,4),divmod(j,4)))

def J(m,n):
    return [[1]*n for _ in range(m)]

def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def scale(a,M):
    return [[a*x for x in row] for row in M]

def add(*args):
    return [[sum(x) for x in zip(*rows,strict=True)] for rows in zip(*args,strict=True)]

def sub(M,N):
    return add(M,scale(-1,N))

def tr(M):
    return list(map(list,zip(*M)))

def mul(M,N):
    return [[sum(x*y for x,y in zip(row,col,strict=True)) for col in zip(*N)] for row in M]

def had(M,N):
    return [[x*y for x,y in zip(a,b,strict=True)] for a,b in zip(M,N,strict=True)]

def block(X,Z,Y):
    return [a+b for a,b in zip(X,Z)] + [a+b for a,b in zip(tr(Z),Y)]

G=[[sign(i,j) for j in O] for i in O]
A=[row[:6] for row in G[:6]]
Z=[row[6:] for row in G[:6]]
Y=[row[6:] for row in G[6:]]
B=scale(F(1,2),had(Z,mul(A,Z)))
P=sub(eye(6),scale(F(1,6),J(6,6)))
R=scale(F(1,12),mul(tr(B),B))
U=sub(sub(eye(10),scale(F(1,10),J(10,10))),R)
assert mul(G,G)==scale(16,eye(16))
assert mul(A,A)==add(scale(2,A),scale(4,eye(6)))
assert mul(B,J(10,1))==scale(0,J(6,1))
assert mul(B,tr(B))==scale(12,P)
assert mul(tr(B),B)==had(Y,mul(tr(Z),Z))
Q=block(eye(6),scale(0,J(6,10)),scale(0,eye(10)))
K1=block(scale(-12,P),scale(2,B),scale(12,R))
K2=block(scale(8,sub(eye(6),J(6,6))),scale(4,add(J(6,10),B)),
         add(scale(F(-24,10),J(10,10)),scale(-8,R),scale(16,U)))
for K,test in [(Q,K1),(mul(Q,mul(G,Q)),K2)]:
    assert had(G,sub(mul(G,mul(K,G)),scale(16,K)))==test

for d,e,x,y,s,r,u in eye(7):  # check every coefficient of the linear identities
    C=block(add(scale(F(d-10*x,6),J(6,6)),scale(s,P)),
            add(scale(x,J(6,10)),scale(y,B)),
            add(scale(F(e-6*x,10),J(10,10)),scale(r,R),scale(u,U)))
    M=had(G,C)
    def inner(K):
        return sum(map(sum,had(C,K)))
    assert inner(K1)==60*(4*y-s+r)
    assert inner(K2)==-40*d-24*e+1024*x+480*y+40*s-40*r+64*u
    alpha=4*y-s+r
    beta=2*y-F(r-u,6)+2*x-F(e-6*x-u,10)-F(d-10*x-s,6)
    assert 30*beta==128*x+80*y+8*u-5*d-3*e-5*alpha
    off=add(scale(alpha,Z),scale(beta,mul(A,Z)))
    skew=block(scale(0,eye(6)),off,scale(0,eye(10)))
    skew[6:]=scale(-1,skew[6:])
    assert sub(mul(G,M),mul(M,G))==skew

def feasible(d):
    delta=5*(1-1/d)-128/(3*d+5)
    return delta<=0 or delta**2*(12*d+16*d**2/(d+1)**2)<=80**2

lo,hi=F(36),F(37)
assert feasible(lo) and not feasible(hi)
for _ in range(80):
    mid=(lo+hi)/2
    if feasible(mid):
        lo=mid
    else:
        hi=mid
def t(d):
    return 3*(d-1)/(3*d+5)
print('All block identities verified.')
for name,l,h in [('d',lo,hi),('t',t(lo),t(hi))]:
    print(name, (10**16*l)//1, (10**16*h)//1+1, '(bounds in units of 1e-16)')

H=scale(F(1,4),G)
for d,e,x,y,s,r,u in eye(7):
    W=add(scale(d,eye(16)),scale(e,G),scale(x,Q),scale(y,K1),scale(s,K2),
          scale(r,mul(Q,G)),scale(u,mul(G,Q)))
    C=had(H,mul(W,H))
    assert had(G,C)==scale(F(1,4),mul(W,H))
    assert scale(4,mul(had(G,C),H))==W
    assert had(H,mul(scale(4,mul(had(G,W),H)),H))==W
print('Both changes of variables verified.')
