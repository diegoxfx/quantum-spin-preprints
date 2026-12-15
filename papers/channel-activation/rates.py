"""Exact and interval checks of helper sizes, rates, and the extension point."""
from fractions import Fraction as F
from flint import arb, fmpq, fmpq_mat, ctx
ctx.prec=192

def need(q,name):
    if not q:
        raise ArithmeticError(name)

def rational(v):
    v=F(v)
    return fmpq(v.numerator,v.denominator)

def sign(i,j):
    return (-1)**sum(0!=a!=b!=0 for a,b in zip(divmod(i,4),divmod(j,4)))

S=(5,8,3,7,2,11)
other=tuple(i for i in range(16) if i not in S)

def extension():
    A=fmpq_mat([[sign(i,j) for j in S] for i in S])
    I=fmpq_mat([[int(i==j) for j in S] for i in S])
    Z=fmpq_mat([[sign(i,j) for j in other] for i in S])
    need((A-I)*(A-I)==5*I,'eigenprojector identity')
    D=Z.transpose()*(A-I)*Z
    need(all(D[i,i]==-6 for i in range(10)),"constant diagonal")
    rt=arb(5).sqrt()
    print('AD boundary',((2+rt)/5).str(20))

def helper(t0,r0,n):
    a=F(t0)/3; r=F(r0)
    B=32*a*a*(1+3*a-2*a*r)/((1-3*a+4*a*r)*(1+5*a-4*a*r))
    E=4*(1+a)*(1-3*a+2*a*r)/(r*(1-2*a+2*a*r))
    delta=1-E/B
    need(n%2==0 and n>=2 and delta>0,"direction")
    need(arb(rational(delta))*4*(n+1)*(n+2)>arb.pi()**2,"Jacobi bound")
    print(t0,'relative gap',arb(rational(delta)).str(12),'erasure dimension',4*(n+2))

def entropy(vals):
    h=arb(0)
    for z in vals:
        if z==0:
            continue
        x=arb(z)
        need(x>0,"entropy positive argument")
        h-=x*x.log()/arb(2).log()
    return h

def rate(t0,r0,s0,low):
    t=F(t0);a=t/3; r=F(r0); s=F(s0)
    p=[(1-t)/16+(t/6 if i in S else 0) for i in range(16)]
    lab=(2,3,4,5)
    gram=[[sum(p[i]*sign(i,k)*sign(i,l) for i in range(16)) for l in lab] for k in lab]
    need(all(gram[i][j]==(1 if i==j else -a) for i in range(4) for j in range(4)),"Gram")
    def ent(x):
        q=[(1-r)/2,r/2+x,(1-r)/2,r/2-x]
        need(min(q)>=0 and sum(q)==1,"letter law")
        B=[sum(q[j]*p[y^k] for j,k in enumerate(lab)) for y in range(16)]
        M=fmpq_mat([[rational(w*q[j]) for j,w in enumerate(row)] for row in gram])
        poly=M.charpoly()
        # All roots are real and nonnegative because these are Gram spectra.
        roots=poly.complex_roots()
        vec=[]
        for root,m in roots:
            need(root.imag.contains(0),"real root")
            if root.real.contains(0):
                need(poly[0]==0 and root.real==0,"exact null root")
            vec.extend([root.real]*m)
        need(len(vec)==4 and sum(vec).contains(1),"all four eigenvalues")
        return entropy([rational(z) for z in B]),entropy(vec)
    average,plus,minus=ent(0),ent(s),ent(-s)
    Ib,Ie=[average[i]-(plus[i]+minus[i])/2 for i in range(2)]
    gain=(Ib-Ie)/2
    print(t0,'r',r0,'h',s0,'B',Ib.str(12),'E',Ie.str(12),'bits',gain.str(18))
    need(gain>arb(rational(low)),"achievable rate")

if __name__=="__main__":
    extension()
    for data in [('.94855484776980367','.07488243855658',575362912),
                 ('.948555','.07488244',1006),('.94856','.075',172),
                 ('.9486','.075',58),('.949','.075',18),('.95','.075',10),
                 ('.955','.075',4),('.965','.075',2)]:
        helper(*data)
    rate('.97','.073','.029','.00004340')
    rate('.975','.109','.054','.00149349')
    rate('.98','.135','.0675','.00375244')
    rate('.99','.182','.091','.01017766')
    rate('1','.23','.115','.02120107')
    print('PASS')
