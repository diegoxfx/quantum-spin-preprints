"""Exact checks for the minor words, paths, and equality cases. Requires SymPy."""
if not __debug__:
    raise RuntimeError("Enable assertions to run this certificate.")


def words():
    from sympy import Matrix, symbols, expand, zeros
    a,b,c,u,v,z=symbols("a b c u v z")
    A,B,C=1-a*a,1-b*b,1-c*c
    E=(1+u*u)*(1+v*v)
    def row(x,y,w,h):return Matrix([x,y,w,h])
    pairs=[(B,row(-u*v,c*u,-a*v,a*c)),(A,row(0,0,-u-b*z*v,c*(-u*v+b*z))),
           (A*B,row(0,0,-v,c)),(C,row(0,v+b*z*u,0,a*(-u*v+b*z))),
           (B*C,row(0,u,0,a)),(A*C,row(0,0,0,-u*v+b*z))]
    # Compare the six words to the explicit matrix products.
    U=Matrix([[1,u*z],[-u,z]])
    V=Matrix([[1,v],[-v,1]])
    def site(r,s):return Matrix.diag(0,1) if s else Matrix.diag(1,r)
    labels=[(0,1,0),(1,0,0),(1,1,0),(0,0,1),(0,1,1),(1,0,1)]
    for (j,k,l),(w,m) in zip(labels,pairs):
        R=site(a,j)*U*site(b,k)*V*site(c,l)
        assert (R.reshape(4,1)-m*(z if k else 1)).applyfunc(expand)==zeros(4,1)
        assert expand(w-A**j*B**k*C**l)==0


def paths():
    from itertools import product
    from collections import Counter
    from sympy import symbols, simplify
    a,b,x,y,p=symbols("a b x y p",real=True)
    d=2*(p-a)-y*y+2*(y-b)**2/(1-a)
    assert simplify((d-(1+a)/(1-a)*(y-2*b/(1+a))**2-2*(p-a)*(1-p)/(1+a)).expand().subs(b*b,p*p-a*a))==0
    counts=Counter()
    for flips in product((0,1), repeat=4):
        histories=[0]*5
        for starts in product((0,1), repeat=4):
            ends=tuple(starts[(i+1)%4]^flips[i] for i in range(4))
            if all((e-s)*(-1)**i>=0 for i,(e,s) in enumerate(zip(ends,starts))):
                histories[sum(e!=s for s,e in zip(starts,ends))]+=1
        val=sum(h*(2-i)**2 for i,h in enumerate(histories))
        assert val-4*int(sum(flips)==0)<=8
        counts[(sum(flips),tuple(histories),val)]+=1
    assert sum(counts.values())==16
    assert {(k,h) for k,h,val in counts}=={
        (0,(2,0,4,0,1)),(1,(0,4,0,2,0)),(2,(2,0,3,0,0)),
        (2,(2,0,4,0,0)),(3,(0,4,0,0,0)),(4,(2,0,0,0,0))}
    for item,n in sorted(counts.items()): print(item,n)
    print("OK")

    # Unequal matching weights in the four-flat-link bound
    R=symbols('R',real=True)
    d=2*(p-a)-y*y+(R*y-2*b)**2/(R*R-2-2*a)
    assert simplify((d-(2*(1+a)/(R*R-2-2*a))*(y-R*b/(1+a))**2-2*(p-a)*(1-p)/(1+a)).expand().subs(b*b,p*p-a*a))==0
    print("Unequal weights OK")


def permutations():
    from itertools import product
    from sympy import symbols,Matrix,simplify
    from collections import Counter
    def runs(seq):
     return sum(a!=b for a,b in zip(seq,seq[1:]+seq[:1]))
    cnt=Counter()
    for pat in product((0,1),repeat=4):
     # physical bit in the order A,D,C,B.
     jumps=runs(pat)
     oriented=[x^(i%2) for i,x in enumerate(pat)]
     assert runs(oriented)==4-jumps
     cnt[(jumps,min(sum(pat),4-sum(pat)))]+=1
    print(cnt)
    # Residual corrections for zero jumps, all t_i=0
    for l in [1,-1]:
     old=(1-l)**2*2+1
     new=(1-l)**2*2+4*(1-2*3/8)**2+(1-4*3/8)**2
     assert old==(2-l)**2 and new<old
    # Single g_D different: upper at A,D,C and lower at B
    lC,lB,aC,aB,hC=symbols('lC lB aC aB hC',complex=True,zero=False)
    g,k=symbols('g k',complex=True,zero=False)
    FC=Matrix([[g,hC*g],[0,k]])
    TC=Matrix([[lC,-2*aC*hC],[0,aC]])
    TB=Matrix.diag(lB,aB)
    L,M=lC*lB,aC*aB
    assert simplify(FC*TC*TB-Matrix([[L*g,-M*g*hC],[0,M*k]]))==Matrix.zeros(2)
    u,v,d,w,c=symbols('u v d w c',positive=True)
    rA=u*w
    rB=1/(d*w)
    rC=u
    rD=d
    assert simplify(rA*rB*rC*rD-rC**2)==0
    assert simplify((rA*rB*rD)-rC)==0
    print("OK")


def alternating():
    from sympy import Matrix,diag,symbols,eye,expand,simplify
    t=symbols('t0:4')
    F=Matrix([[0,1],[1,0]])
    T=eye(2)
    for a in t:
        T=T*diag(1,a)*F
    assert T==diag(t[1]*t[3],t[0]*t[2])
    c,d,l,k,hC,hD,hB,hA=symbols('c d l k hC hD hB hA',complex=True,zero=False)
    x,y=symbols('x y',complex=True,zero=False)
    TC=Matrix([[l,-2*c*hC],[0,c]])
    TB=Matrix([[d,0],[-2*d*hB,k]])
    L=TC*TB.T
    theta=c*k/(l*d)
    FC=Matrix([[1,hC],[0,x]])
    FD=Matrix([[hD,1],[y,0]])
    B=FD*L.inv().T
    A=FC*L
    assert simplify(A[0,1]/A[0,0]+2*hB+theta*hC)==0
    assert simplify(B[0,0]/B[0,1]-2*hB-theta*(hD+2*hC))==0
    assert simplify(A[1,1]/A[0,0]-x*theta)==0
    assert simplify(B[1,0]/B[0,1]-y*theta)==0
    e,f,g=symbols('e f g',real=True)
    assert expand(-g*g+g*(e+f-2)+(e-1)*(f-1)-(e*f-2)+(1-g)*(e+f-3-g))==0
    print("OK")

if __name__=='__main__':
    words()
    paths()
    permutations()
    alternating()
    print("All flat-link identities verified.")
