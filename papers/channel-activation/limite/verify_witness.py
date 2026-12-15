"""Direct rational solution of the SLD equation for the four-label test."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
S=[5,8,3,7,2,11]
labels=[2,3,4,5]
I=range(4)
def sign(i,j):
    return (-1)**sum(0!=a!=b!=0 for a,b in zip(divmod(i,4),divmod(j,4)))

def solve(A):
    for i in range(len(A)):
        k=next(j for j in range(i,len(A)) if A[j][i])
        A[k],A[i]=A[i],A[k]
        A[i]=[x/A[i][i] for x in A[i]]
        for j,row in enumerate(A):
            if j!=i:
                A[j]=[x-row[i]*y for x,y in zip(row,A[i])]
    return [row[-1] for row in A]

def check(t,r):
    p=[(1-t)/16+t*(i in S)/6 for i in range(16)]
    a=t/3
    q=[(1-r)/2,r/2,(1-r)/2,r/2]
    x=[0,1,0,-1]
    B=F(0)
    for y in range(16):
        W=[p[y^k] for k in labels]
        B+=sum(W[i]*x[i] for i in I)**2/sum(W[i]*q[i] for i in I)
    G=[[sum(p[z]*sign(z,i)*sign(z,j) for z in range(16)) for j in labels] for i in labels]
    assert all(G[i][j]==(1 if i==j else -a) for i,j in product(I,I))
    # T=U diag(q) U*, X=U diag(x) U*.  The SLD L=U M U* satisfies
    # diag(q) G M + M G diag(q) = 2 diag(x).
    A=[[q[i]*G[i][k]*(l==j)+(i==k)*G[l][j]*q[j] for k,l in product(I,I)]
       +[2*x[i]*(i==j)] for i,j in product(I,I)]
    M=solve(A)
    E=sum(x[i]*G[i][k]*M[4*k+l]*G[l][i] for i,k,l in product(I,I,I))
    assert E==4*(1+a)*(1-3*a+2*a*r)/(r*(1-2*a+2*a*r))
    assert B==32*a*a*(1+3*a-2*a*r)/((1-3*a+4*a*r)*(1+5*a-4*a*r))
    assert B>E
    print('t =',t,'r =',r,'B-E =',B-E,'~',float(B-E))
check(F(949,1000), F(3,40))
check(F('0.94855484776981'),F('0.07488244'))
check(F('0.94855484776980367'),F('0.07488243855658'))
