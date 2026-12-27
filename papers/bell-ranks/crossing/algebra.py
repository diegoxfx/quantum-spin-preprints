"""Symbolic identities and the rational and Arb checks at the center."""
if not __debug__:
    raise RuntimeError("Enable assertions to run this certificate.")

from flint import arb,fmpq,ctx
ctx.prec=96
ctx.threads=1
scalar=fmpq
class D:
    def __init__(self,x,s=-1):
        self.a=scalar(x)
        self.g=tuple(scalar(int(k==s)) for k in range(3))
        self.h=tuple(scalar(0) for _ in range(9))
    def __add__(self,y):
        if not isinstance(y,D):y=D(y)
        x=D(self.a+y.a)
        x.g=tuple(a+b for a,b in zip(self.g,y.g))
        x.h=tuple(a+b for a,b in zip(self.h,y.h))
        return x
    __radd__=__add__
    def __mul__(self,y):
        if not isinstance(y,D):y=D(y)
        x=D(self.a*y.a)
        x.g=tuple(self.a*b+y.a*a for a,b in zip(self.g,y.g))
        x.h=tuple(self.a*y.h[3*i+j]+y.a*self.h[3*i+j]+self.g[i]*y.g[j]+self.g[j]*y.g[i] for i in range(3) for j in range(3))
        return x
    __rmul__=__mul__
    def __neg__(self): return self*(-1)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return (-self)+y
    def inv(self):
        x=D(1/self.a)
        x.g=tuple(-a*x.a*x.a for a in self.g)
        x.h=tuple((2*self.g[i]*self.g[j]*x.a-self.h[3*i+j])*x.a*x.a for i in range(3) for j in range(3))
        return x
    def __truediv__(self,y):return self*(y if isinstance(y,D) else D(y)).inv()
    def __rtruediv__(self,y):return self.inv()*y
    def __pow__(self,n):
        if n==4: return (self*self)**2
        assert n==2
        return self*self
def forms(h,j,w):
    X=(1+2*h-h*h)/(1+h*h)
    Y=(1-2*h-h*h)/(1+h*h)
    A=2*w/(1+w*w);c=(1-w*w)/(1+w*w)
    G=c*(1+2*j-j*j)/(1+j*j)
    B=c*(1-2*j-j*j)/(1+j*j)
    def side(e):
        T=A*A
        t=X/G*(1+((106-620*T-280*h-46*j)*T+e*555*A)/1000)
        s=Y/B*(1+((702+510*T+133*h+39*j)*T+e*555*A)/1000)
        u=(1-T*(780-14*h-9*j-28*T)/1000)*t/(B*(1+s))
        v=(1-T*(757+28*h+14*j+250*T)*t/1000)*s/(G*(1+t))
        assert min(t.a,s.a)>0 and min(G.a,B.a)>0
        N=(1+t)*(1+s)
        m=A*u;n=A*v
        H=1+2*m*m;K=1+2*n*n
        z1=G*(t-B*(1+s)*u)
        z2=B*(-s+G*(1+t)*v)
        z3=A*(-G*B*u*v+B*s*u+G*t*v)
        Z=z2*n-z1*m-2*m*n*z3
        c0=X**2*Y**2*H*K+2*X**4*Z**2/(G*t)**2/K
        c1=Y**2*(G*t)**2*K+X**2*(z1*z1+z2*z2+2*z3*z3)
        c2=X**2*(B*s)**2*H
        c3=(G*t*B*s)**2
        return tuple(8*x/N**2 for x in (c0,c1,c2,c3))
    return tuple(a+b for a,b in zip(side(1),side(-1)))
def algebra():
    import sympy as sp
    t,s,m,n,alpha,gamma=sp.symbols("t s m n alpha gamma",real=True)
    b0,b1,b2,c0,c1,c2=sp.symbols("b0 b1 b2 c0 c1 c2",complex=True)
    G,B,A,U,V=sp.symbols("G B A U V", real=True)
    x,y=sp.symbols("x y",complex=True)
    o=sp.sqrt(2)
    substitutions={m:o*A*U,n:o*A*V,alpha:o*A/B,gamma:G/B}
    # Substitute m and n in every term.
    z1=G*(t-(1+s)*B*U)
    z2=B*((1+t)*G*V-s)
    z3=A*(-G*B*U*V+B*s*U+G*t*V)
    v1=gamma*(t-(1+s)*m/alpha)
    v2=gamma*(1+t)*n/alpha-s
    v3=-gamma*m*n/alpha+s*m+gamma*t*n
    for l,r in ((v1,z1/B),(v2,z2/B),(v3,o*z3/B)):
        assert sp.cancel(l.subs(substitutions)-r)==0
    W12=(b0-m*b2)*(c0+n*c2)
    W13=v1*b2*c0+v2*b0*c2+v3*b2*c2
    W14=-s*(b0-m*b2)*c1
    W23=-gamma*t*b1*(c0+n*c2)
    W34=-gamma*s*t*b1*c1
    assert sp.expand(W12*W34+W14*W23)==0
    W=W12-alpha/gamma*W13+b1*(gamma*c0-alpha*c2)*W14+c1*(1+alpha*b2)*W23+c0*W34
    assert sp.cancel(W.subs({b0:1,c1:-1/(gamma*b1)})-(1+t)*(1+s)*c0)==0
    assert sp.cancel(((n*v2-m*v1-m*n*v3)*B/o).subs(substitutions)-(z2*A*V-z1*A*U-2*A*A*U*V*z3))==0
    # Minors at A with the determinant at C left free.
    c=sp.Matrix([1,0]);k=sp.Matrix([x,c0]);g=sp.Matrix([y,c1])
    q=b1*(-gamma*c+alpha*g);p=g+b2*(-gamma*c+alpha*g)
    a=sp.Matrix.hstack(q,p,-c,-k)
    for i,j,v in ((0,1,1),(0,2,-alpha/gamma),(0,3,b1*(gamma*c0-alpha*c2)),(1,2,c1*(1+alpha*b2)),(2,3,c0)):
        assert sp.cancel((a[:,[i,j]].det()-v).subs(c2,y*c0-x*c1).subs(c1,-1/(gamma*b1)))==0
    print("All minor identities and signs verified.")



def area():
    import sympy as sp
    from itertools import combinations

    a = sp.symbols("a1:4")
    e = sp.symbols("e1:4")
    c, t = sp.symbols("c t")
    z = sp.symbols("z1:4")
    n = c + sum(a)
    B = sp.Matrix(3, 3, lambda i,j: n-2*a[i] if i==j else e[3-i-j])
    K = sp.Matrix([[-n,*e], *[[e[i],*B.row(i)] for i in range(3)]])
    r = tuple(x*x-y*y for x,y in zip(a,e))
    p0 = sum(x*x for x in r) - 2*sum(x*y for x,y in combinations(r,2))
    p1 = 2*(sum(x*(2*w-sum(r)) for x,w in zip(a,r))-2*(sp.prod(a)-sp.prod(e)))
    p = p0+c*p1-4*c*c*sum(x*y for x,y in combinations(a,2))-2*c**3*sum(a)-c**4
    assert (K.det(method='berkowitz')-p).expand()==0
    R=sp.symbols("R1:4")
    rr=2*R[0]-sum(R)
    bnd=p.xreplace({x*x:x*x for x in a}).subs({x*x:y*y-v*v for x,y,v in zip(e,a,R)})
    bnd=bnd.subs(sp.prod(e),sp.prod(a)-a[0]*R[1]*R[2])
    assert bnd.subs({a[1]:R[1],a[2]:R[2],c:rr}).expand()==0
    # Radicand of g. For product(1+t*y) with sum y=0 the t^2
    # coefficient of the square root is -sum(y^2)/4.
    y=[sum(z)/2]+[x-sum(z)/2 for x in z]
    assert sum(y)==0
    ij=((0,1),(0,2),(0,3))
    coeffs={}
    for pair,aa,ee in zip(ij,a,e):
        coeffs[pair]=(aa+ee)/2
        coeffs[tuple(sorted(set(range(4))-set(pair)))]=(aa-ee)/2
    q=sum(d*(1+t*y[i])*(1+t*y[j]) for (i,j),d in coeffs.items())
    rad=(q+c*(1-sp.Rational(1,4)*t*t*sum(x*x for x in y))).expand()
    assert rad.coeff(t,0)==n
    v=sp.Matrix(z)
    assert rad.coeff(t,1)==sp.Matrix(e).dot(v)
    assert (4*rad.coeff(t,2)+(v.T*B*v)[0]).expand()==0
    # Exterior identity with an arbitrary non-symmetric G.
    G=sp.Matrix(4,4,sp.symbols("g:16"))
    pairs=tuple(combinations(range(4),2))
    L=sp.Matrix(6,6,lambda i,j:G.extract(pairs[i],pairs[j]).det())
    J=sp.zeros(6)
    for i,b in enumerate((1,-1,1,1,-1,1)):
        J[i,5-i]=b
    assert J*J==sp.eye(6)
    assert (L.T*J*L-G.det(method='berkowitz')*J).applyfunc(sp.expand)==sp.zeros(6)
    print("ok: scalar Hessian, determinant, positive root and 36 exterior identities")


def triangular():
    import sympy as sp



    d,e,b,u,v,w = sp.symbols("d e b u v w",complex=True,zero=False)
    B = sp.Matrix([[b,0],[u,1]])
    C = sp.Matrix([[-1,v],[0,e]])
    D = sp.Matrix([[d,0],[w,1]])
    A = -(D.T*C*B.T).inv()
    assert A[1,0]==0 and sp.simplify(A[0,0]*b*d)==1 and sp.simplify(A[1,1]*e)==-1
    assert sp.simplify(A*D.T*C*B.T+sp.eye(2))==sp.zeros(2)
    print("Ring and triangular signs verified.")


def equality():
    from itertools import product
    import sympy as sp
    from sympy import Matrix as mat
    e0,e1=sp.eye(2).columnspace()
    def kron(x,y):
        return sp.kronecker_product(x,y)
    def dot(x,y):
        return (x.H*y)[0]
    def norm2(x):
        return dot(x,x)
    def blk(*xs):
        return mat.hstack(*xs)
    xi,eta=sp.symbols('xi eta',complex=True,zero=False)
    q,p,t,s=e0,e1,e0,e1
    U=q/xi;c=-U;z=xi*t
    g=p;k=g/eta;V=-k
    f=-xi*t;h=eta*s
    def reduce(x):
        return sp.cancel(x.subs({sp.conjugate(xi):1/xi,sp.conjugate(eta):1/eta}))
    m=kron(q,t)+kron(U,z)
    n=kron(p,k)-kron(V,g)
    assert reduce(norm2(m)-4)==reduce(norm2(n)-4)==0
    assert reduce(dot(m,kron(U,t))*norm2(c)*norm2(f)-2/xi)==0
    assert reduce(norm2(n)*dot(z,t)*norm2(h)/2-2/xi)==0
    assert reduce(dot(n,kron(V,k))*norm2(s)*norm2(h)+2/eta)==0
    assert reduce(norm2(m)*dot(g,k)*norm2(f)/2-2/eta)==0
    print('Both phase identities verified.')
    def compact(S):
        return sum((X.H*X for X in S),start=sp.zeros(S[0].cols))==sp.eye(S[0].cols)
    signs=(-1,1)
    bmap=lambda a:blk(e0,e1,a*e0)/sp.sqrt(2)
    cmap=lambda b:blk(e0,e1,b*e1)/sp.sqrt(2)
    assert compact([bmap(a) for a in signs]) and compact([cmap(b) for b in signs])
    for a,b in product(signs,repeat=2):
        amap=lambda lam:blk(e0,e1,lam*a*e0,-lam*b*e1)/sp.sqrt(2)
        assert compact([amap(lam) for lam in signs])
        q,p,U,V=amap(1).columnspace()[:2]+[amap(1)[:,2],amap(1)[:,3]]
        t,s,z=(bmap(a)[:,i] for i in range(3))
        c,k,g=(cmap(b)[:,i] for i in range(3))
        f,h=e0,e1
        M=q*t.T+p*s.T
        N=c*f.T+k*h.T
        R=U*f.T+V*h.T
        S=-c*z.T+g*s.T
        out=mat([(M[i,j]*N[k,l]+R[i,l]*S[k,j])/sp.sqrt(8) for i,j,k,l in product((0,1),repeat=4)])
        y=sp.zeros(16,1)
        y[3]=y[12]=sp.Rational(1,8)
        y[6]=y[9]=sp.Rational(a*b,8)
        assert out==y and norm2(out)==sp.Rational(1,16)
    print('Complete sign protocol with four exact success weights 1/16.')


if __name__=='__main__':
    area()
    triangular()
    equality()
    # Rational bounds on the domain where GB>1/4.
    h0,j0,w0=(fmpq(i,1000) for i in (415,350,580))
    assert (1+h0)**2>2
    assert 1-8*j0**2/(1+j0**2)**2<fmpq(1,4)
    assert ((1-w0**2)/(1+w0**2))**2<fmpq(1,4)

    algebra()
    zero=forms(*[D(0,i) for i in range(3)])
    assert all(z.a==1 and z.g==(0,0,0) for z in zero)
    print("Exact center values equal one. All four gradients vanish.")
    scalar=arb
    fs=forms(*[D(arb(0,2**-15),i) for i in range(3)])
    for z in fs:
        sups=tuple((z.h[3*i+i]+sum(abs(z.h[3*i+j]) for j in range(3) if i!=j)).upper() for i in range(3))
        assert all(v < arb(-1)/20 for v in sups)
        print("Hessian disc upper bounds",tuple(float(x) for x in sups))
    assert arb(0,2**-15).contains(arb(2**-15))
    print("OK")
