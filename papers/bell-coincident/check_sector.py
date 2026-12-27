"""Exact polynomial and column identities. Requires SymPy and sector.json."""
if not __debug__:
    raise RuntimeError("This certificate requires enabled assertions.")
from pathlib import Path
import json
import sympy as s
def grams():
    x,y,t,l=s.symbols('x y t l',real=True)
    h=1+1/l+(1+l)*x*x+(x-y)**2+(5+l)*t*t
    k=1+2*y*y
    u=h+l*k-3
    v=h*y-l*k*x
    d=h*(1+y*y)+l*k*x*x+k/2+t*t
    j=k/2-2*t*t
    a=s.Rational(21,20)
    targets=[u*(d+a*a*j)-(v+3*a*t)**2, u*d-v*v-3*a*t*v]
    n,m,*grams=json.loads(Path(__file__).with_name('sector.json').read_text())
    assert a==s.Rational(n,m) and len(grams)==2
    even=[l-1,x*x,y*y,t*t,x*y,x*t,y*t]
    odd=[x,y,t,l*x,l*t]
    B=[even+[l*r for r in (x*x,t*t,x*y,x*t,y*t)],
       odd+[l*y]+[r*y*(x+y) for r in (x,y,t)],
       even,odd+[r*y*(x+y) for r in (x,t)]]
    for q,(den,coeff) in zip(targets,grams):
        assert type(den) is int and den>0
        assert all(type(z) is int for z in coeff)
        val=iter(coeff)
        p=0
        for w,b in zip((1,1,l,l),B):
            r=len(b)
            M=s.zeros(r)
            for i in range(r):
                for k in range(i+1):
                    M[i,k]=M[k,i]=next(val)
            for i in range(1,r+1):
                assert M[:i,:i].det(method='domain-ge')>0
            vec=s.Matrix(b)
            p+=w*(vec.T*M*vec)[0]
        assert next(val,None) is None
        assert s.expand(p-den*l*l*q.subs({z:z/s.sqrt(l) for z in (x,y,t)}))==0
        print('Exact integer identity and 35 positive leading principal minors. Denominator',den)
def columns():
    # Use separate variables for conjugates and an explicit involution.
    Q,S,t=s.symbols('Q S t',real=True)
    x,y,J,D,X,Y,j,d=s.symbols('x y J D X Y j d')
    swap={x:X,y:Y,J:j,D:d,X:x,Y:y,j:J,d:D}
    def norm(z):
        if isinstance(z,s.MatrixBase):
            return s.expand((z.xreplace(swap).T*z)[0])
        return s.expand(z*z.xreplace(swap))
    prod=s.kronecker_product
    r=Q*Q/(S*S);L=r*r
    # The factors a,b,c cancel in pairs before taking the norms.
    q=s.Matrix([0,Q]);s0=s.Matrix([0,S])
    p=s.Matrix([1,r*(x+t)])/Q;e=s.Matrix([1,r*(x-t)])/Q
    t0=s.Matrix([1,y-t])/S;w=s.Matrix([1,y+t])/S
    alpha=(J+D)*S*S; gamma=(J-D)*S*S
    fl=2*s0+gamma*w-alpha*t0
    Z=1+t*J
    P=norm(p)*norm(fl)*norm(prod(e,s0)-prod(q,w))/4
    P2=norm(e)*norm(fl)*norm(prod(p,s0)-prod(q,t0))/4
    Y0=norm(prod(q,t0,q-gamma*e,w)+prod(q+alpha*p,w,q,t0))/2
    H=sum((1+L*norm(x+i*t))*(1+L+L*norm(x-y-2*i*t)) for i in (-1,1))/(2*L)
    T=(1+norm(y+t))*(1+norm(y-t))
    K=T-2*t*t
    h=1+1/L+(1+L)*norm(x)+norm(x-y)+(5+L)*t*t
    k=1+2*norm(y)
    assert s.expand((P+P2)/2-H*(norm(D)+norm(Z-y*D)))==0
    assert s.expand(Y0/2-L*K*norm(Z+x*D)-2*L*t*t*norm(x*J+t*D)-T*(norm(J)+norm(D))/2)==0
    assert s.expand(H-h-L*sum(norm(x+i*t)*norm(x-y-2*i*t) for i in (-1,1))/2)==0
    assert s.expand(K-k-(norm(y)-t*t)**2+t*t*(y-Y)**2)==0
    assert s.expand(T-4*t*t-norm(1+(y-t)*(Y+t)))==0
    print('Complex column identities and remainders for H, K and T.')
if __name__=='__main__':
    grams()
    columns()
