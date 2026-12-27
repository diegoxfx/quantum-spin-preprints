"""Interval certification for the real diagonal label. Python 3.10+, no dependencies."""
from pathlib import Path
from diagonal import F, blocks, controls

S=10**80
class Box:
    def __init__(self,l,h):
        assert l<=h
        self.l,self.h=l,h
    def __neg__(self): return Box(-self.h,-self.l)
    def __add__(self,x):
        x=box(x)
        return Box(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return (-self)+x
    def __mul__(self,x):
        x=box(x)
        t=(self.l*x.l,self.l*x.h,self.h*x.l,self.h*x.h)
        return Box(min(t)//S,-((-max(t))//S))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return Box(S*S//self.h,-((-S*S)//self.l))
    def __truediv__(self,x):return self*box(x).inv()
    def __rtruediv__(self,x):return self.inv()*x
    def mag(self):return max(abs(self.l),abs(self.h))

def box(v):
    if isinstance(v,Box):return v
    assert isinstance(v,(int,F))
    n=v*S
    return Box(n//1,-((-n)//1))

zero=box(0)
one=box(1)
def jet(x):
    if isinstance(x,Jet):return x
    return Jet({():box(x)})

class Jet:
    # Ordinary Taylor coefficients through order two.
    def __init__(self,t):self.t=t
    def __getitem__(self,index):return self.t.get(tuple(sorted(index)),zero)
    def __neg__(self):return Jet({k:-v for k,v in self.t.items()})
    def __add__(self,x):
        d=self.t.copy()
        for k,v in jet(x).t.items():d[k]=d.get(k,zero)+v
        return Jet(d)
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return (-self)+x
    def __mul__(self,x):
        d={}
        for k,v in self.t.items():
            for l,w in jet(x).t.items():
                if len(k)+len(l)<=2:
                    h=tuple(sorted(k+l))
                    d[h]=d.get(h,zero)+v*w
        return Jet(d)
    __rmul__=__mul__
    def inv(self):
        a=self[()].inv()
        y=Jet({k:v for k,v in self.t.items() if k})*a
        return (1-y+y*y)*a
    def __truediv__(self,x):return self*jet(x).inv()
    def __rtruediv__(self,x):return self.inv()*x

def system(z):
    arg=[Jet({():x,(j,):one}) for j,x in enumerate(z)]
    ss=[d-b*b/a for a,b,d in blocks(*arg[:9])]
    f=sum(x*y for x,y in zip(ss,arg[9:]))
    equations=ss+[sum(arg[9:])-1]
    Y=[u[()] for u in equations]+[f[j,] for j in range(1,9)]
    J=[[u[l,] for l in range(13)] for u in equations]
    J+=[[f[j,l]*(1+(j==l)) for l in range(13)] for j in range(1,9)]
    return Y,J

def inverse(J):
    # Exact inversion of rounded midpoints. Quality checked independently below.
    n=len(J)
    A=[[F((v.l+v.h)//2,S) for v in row]+[F(int(i==j)) for j in range(n)]
       for i,row in enumerate(J)]
    for i in range(n):
        j=max(range(i,n),key=lambda j:abs(A[j][i]))
        A[i],A[j]=A[j],A[i]
        A[i]=[x/A[i][i] for x in A[i]]
        for j in range(n):
            if i!=j:A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    return [[box(v) for v in row[n:]] for row in A]

def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))

def isolate():
    z=[box(F(x)) for x in Path(__file__).with_name('contact.txt').read_text().split()]
    assert len(z)==13 and all(x.l==x.h for x in z)
    radius=S//10**48
    wide=[x+Box(-radius,radius) for x in z]
    assert all(wide[l].l>0 for l in [0,1,2,9,10,11,12])
    Y,J=system(z)
    _,K=system(wide)
    R=inverse(J)
    for i,row in enumerate(R):
        assert dot(row,Y).mag()<radius//100
        assert sum((dot(row,col)-int(i==j)).mag() for j,col in enumerate(zip(*K)))<S//10**25
    return wide

def verify(z):
    m=z[0]
    c=(m*m-1)/(m*m+1)
    for v,digits in [(m,20694529268463561120967997625135996892221),
                     (c,6214010920044750443022268475307770143277)]:
        assert digits*S<v.l*10**40 and v.h*10**40<(digits+1)*S
    for l,w in enumerate(controls(*z[:9])):
        for a,b,d in zip(w[::3],w[1::3],w[2::3],strict=True):
            assert a.l>60*S
            if l>0:assert (a*d-b*b).l>3000*S
    print('Four rank-one blocks at contact. All later controls positive definite.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    verify(isolate())
