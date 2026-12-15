"""A rational witness. Needs python-flint only. No floating point decision."""
from flint import fmpq as q, fmpq_mat as Mat, arb, ctx
if not __debug__:
    raise RuntimeError("Run without -O so that assertions are enabled.")
ctx.prec=192
colors = """411223322330011
141232301012323
114011023322332
220422031133113
231241313203102
321214330121230
330033412211221
202313142023131
213130224313120
303121203431212
312302121341203
022331133114022
033112211220433
123103232102341
132320110232314""".splitlines()
K=range(16)
J=range(1,16)
def mat(f):return Mat([[f(i,j) for j in J] for i in J])
def chi(i,j):return (-1)**sum(0!=a!=b!=0 for a,b in zip(divmod(i,4),divmod(j,4)))
def col(f):return Mat([[f(i)] for i in J])
def rank_projector(p,n):
 assert p==p.transpose() and p*p==p and p.rank()==n
def build(a,c,r):
 H,N,L,K3,I=[mat(lambda i,j:int(colors[i-1][j-1]==str(k))) for k in range(5)]
 P=mat(lambda i,j:q(1,15))
 Q=I-(I+H)*q(1,3)
 V=K3*Q*q(1,2)
 W=(N-L)*q(1,2)
 F=(Q+(V*(1-3*r*r)+W*(2*r))*(1/(1+3*r*r)))*q(1,2)
 rank_projector(P,1)
 rank_projector(F,5)
 assert P*F==Mat(15,15) and a>0 and c>0
 return P*a+F*c
def check(t,M):
 S={5,8,3,7,2,11}
 p=[(1-t)/16+t*int(i in S)/6 for i in K]
 assert sum(p)==1 and min(p)>0
 g=[sum(p[i]*chi(i,j) for i in K) for j in K]
 v=col(lambda j:g[j])
 b=mat(lambda i,j:int(i==j)+g[i^j]*M[i-1,j-1])
 gb=(v.transpose()*b.solve(v))[0,0]
 one=col(lambda j:1)
 ge=sum(p[i]*(one.transpose()*(M+mat(lambda j,k:int(j==k)*p[i]/p[i^j])).solve(one))[0,0] for i in K)
 # Noncommuting base weights at k=0,1.
 Z=mat(lambda i,j:int(i==j)*chi(i,1))
 assert M*Z*M*Z!=Z*M*Z*M
 assert gb>ge
 if t==q(94409904743266,10**14):
    assert q(959,10**15)<gb-ge<q(961,10**15)
 if t==q(9441,10000) and M[0,0]==build(q(988,100),q(2742,100),q(-115,10000))[0,0]:
    assert gb-ge>q(705,10**8)
 print("t",t,"raw B",float(gb),"raw E",float(ge),"raw gap",float(gb-ge))
 return 1-ge/gb
if __name__=='__main__':
 check(q(9441,10000),build(q(988,100),q(2742,100),q(-115,10000)))
 check(q(94409904743266,10**14),build(q(9876906,10**6),q(27424134,10**6),q(-11472455,10**9)))

 M=build(q(9876906,10**6),q(27424134,10**6),q(-11472455,10**9))
 for t,n in [(q(94409904743266,10**14),1213514),(q(9441,10**4),446),
             (q(9442,10**4),42),(q(945,1000),14),(q(95,100),6),
             (q(96,100),4)]:
    delta=check(t,M)
    assert n%2==0 and n>=2 and arb(4*(n+1)*(n+2)*delta)>arb.pi()**2
    print("relative gap",arb(delta).str(12),"helper dimension",n+16)
 print("PASS")
