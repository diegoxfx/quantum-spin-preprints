"""Independent exact check for the two-qutrit data in arXiv:2611.34921v2.
Usage: python blocks.py [d3.json]
Requires python-flint. Only the data format is taken from code/README.md.
The unnormalised symmetric tensor e_a corresponds to (m!/a!) x^a.
Represent the positive input by x and the conjugate input by y. Use
H_l = ker sum(d/dx_i d/dy_i) in bidegree (l,l), embedded via s^(m-l)
where s = x.y. Every highest-weight vector, raising/lowering operation and
change of basis is computed in polynomial coordinates.
"""
import sys, json, hashlib, time, heapq
from collections import defaultdict, Counter
from functools import cache
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path
from flint import fmpq as R, fmpq_mat as Mat, fmpz_mat as ZMat, fmpz as Z

if not __debug__:
    raise RuntimeError("Assertions are mandatory. Run Python without -O.")
start=time.monotonic()
def log(*x): print(f'{time.monotonic()-start:7.2f}s', *x, flush=True)
D=range(3)
O=tuple(product(D, repeat=2))
def e(i): return tuple(int(i==j) for j in D)
def plus(a,b): return tuple(i+j for i,j in zip(a,b))
def sub(a,b): return tuple(i-j for i,j in zip(a,b))
def dotlabel(o): return plus(e(o[0]),e(o[1]))
def move(a,i,j): return plus(sub(a,e(j)),e(i))
def dim(w):
    a,b,c=w
    return (a-b+1)*(b-c+1)*(a-c+2)//2
def weights(l):
    for i,j in combinations_with_replacement(D,2):
        w=plus((l,0,-l),dotlabel((i,j)))
        if w[0]>=w[1]>=w[2]: yield w
def places(m,d):
    """All monomials x^a y^b with a-b=d, in reverse lexicographic order."""
    u=tuple(max(i,0) for i in d)
    v=tuple(max(-i,0) for i in d)
    assert sum(u)==sum(v)
    r=m-sum(u)
    for i in range(r,-1,-1):
        for j in range(r-i,-1,-1):
            t=i,j,r-i-j
            yield plus(u,t),plus(v,t)
def action(p,i,j):
    """E_ij on x, dual y, and both fundamental outputs."""
    new=defaultdict(int)
    for (a,b,o),v in p.items():
        if a[j]: new[move(a,i,j),b,o]+=a[j]*v
        if b[i]: new[a,move(b,j,i),o]-=b[i]*v
        if o[0]==j: new[a,b,(i,o[1])]+=v
        if o[1]==j: new[a,b,(o[0],i)]+=v
    return {k:v for k,v in new.items() if v}
@cache
def tops(l,w):
    keys=[(a,b,o) for o in O for a,b in places(l,sub(w,dotlabel(o)))]
    assert keys
    rows=defaultdict(lambda:[0]*len(keys))
    for n,(a,b,o) in enumerate(keys):
        for i in D:
            if a[i] and b[i]:
                rows['trace',sub(a,e(i)),sub(b,e(i)),o][n]+=a[i]*b[i]
        for i in (0,1):
            for k,v in action({(a,b,o):1},i,i+1).items(): rows[i,k][n]+=v
    mat=Mat(list(rows.values())) if rows else Mat(0,len(keys))
    v,rk=mat.rref()
    pivot=[next(j for j in range(len(keys)) if v[i,j]) for i in range(rk)]
    ans=[]
    for free in range(len(keys)):
        if free in pivot: continue
        p={keys[free]:R(1)}
        for i,j in enumerate(pivot):
            if v[i,free]: p[keys[j]]=-v[i,free]
        assert not action(p,0,1) and not action(p,1,2)
        ans.append(p)
    return ans
@cache
def types(w):
    a,b,c=w
    return [(l,i) for l in range(max(0,a-2),a+1) if w in weights(l)
            for i in range(len(tops(l,w)))]
@cache
def fac(a):
    return prod(factorial(i) for i in a)
def inner(p,q):
    return sum((v*q[k]*fac(k[0])*fac(k[1]) for k,v in p.items() if k in q), R(0))
@cache
def scale(m,l):
    # Fischer norm x^a y^b -> a!b!, with adjoint of s given by the trace.
    # Delta(s^r h)=r(2l+r+2)s^(r-1)h. Divide the result by (m!)^2.
    return R(factorial(m-l)*factorial(m+l+2),factorial(2*l+2)*factorial(m)**2)
def poly(w,t):
    l,i=t
    return tops(l,w)[i]
def blockdiag(blocks):
    n=sum(b.nrows() for b in blocks)
    M=Mat(n,n)
    k=0
    for b in blocks:
        for i in range(b.nrows()):
            for j in range(b.ncols()): M[k+i,k+j]=b[i,j]
        k+=b.nrows()
    return M
def psd(m,name):
    # Exact Schur complement with positive pivots. On a zero pivot every
    # off-diagonal component in that row must vanish as well.
    assert m==m.transpose(), ('asymmetric',name)
    n=m.nrows()
    rank=0
    t=m.tolist()
    for i in range(n):
        z=t[i][i]
        assert z>=0, ('negative pivot',i,name)
        if not z:
            assert not any(t[i][i:]), ('nonzero row',name)
            continue
        rank+=1
        for j in range(i+1,n):
            if not t[i][j]: continue
            f=t[i][j]/z
            for k in range(j,n):
                if t[i][k]: t[j][k]-=f*t[i][k]
    return rank
def local(s):
    m=s['space']['symmetric']
    a=s['map']
    alpha=R(a['trace'])
    # Direct reduction is CP. Transposed reduction has Choi bounded above
    # by I since it is a compression of swap on the first input and output.
    if 'reduced' in a:
        beta=R(a['reduced'])
        assert beta>=0 and alpha>0
        return (m,False,alpha,beta/m)
    beta=R(a['reduced_transpose'])
    assert beta<0 and alpha+beta>0
    return (m,True,alpha,beta/m)
def load(path):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='8c60991127edb41274b586aff86abcf233ee40e8865256ccb97f73535b5b7a36'
    doc=json.loads(raw)
    s=doc['solution']
    pairs=list(zip(map(local,s['alice']),map(local,s['bob'])))
    assert len(pairs)==8 and all(ma==mb and tx!=ty for (ma,tx,*_), (mb,ty,*_) in pairs)
    assert s['q']['pairs']==[[i,i] for i in range(8)]
    assert [x[:2] for x in s['source']]==s['q']['pairs']
    g=[R(r) for i,j,r in s['source']]
    blocks={tuple(b['weight']):Mat([[R(x) for x in row] for row in b['form']]) for b in s['q']['blocks']}
    assert len(blocks)==len(s['q']['blocks'])==139
    assert doc['state']['dimension']==3
    return pairs,g,blocks,R(doc['state']['b'],doc['state']['a'])
def columns(m,w,tx):
    # Merge the 9 possible output indices, keeping the ground-truth JSON order.
    def part(o):
        for x,y in places(m,sub(w,dotlabel(o))):
            a,b=(x,y) if tx else (y,x)
            yield (tuple(-i for i in a+b),o),(a,b,o)
    for _,k in heapq.merge(*(part(o) for o in O)): yield k
def form_block(w,A,B,gs):
    """Change-of-basis columns at the first independent monomial keys,
    together with the Choi form and the coordinates of the seed."""
    m,tx,_,_=A
    tt=[t for t in types(w) if t[0]<=m]
    if not tt: return None
    n=len(tt)
    P=[poly(w,t) for t in tt]
    @cache
    def value(a,b,o):
        x,y=(a,b) if tx else (b,a)
        out=[]
        for (l,_),p in zip(tt,P):
            ans=R(0)
            for (u,v,op),z in p.items():
                if op!=o: continue
                t=sub(x,u)
                if min(t)<0: continue
                assert sub(y,v)==t
                ans+=(factorial(m-l)//fac(t))*z
            out.append(ans)
        return out
    def incoming(mapdata,a,ob):
        _,trans,alpha,beta=mapdata
        yield a,ob,alpha
        for old in D:
            # E_uv |v><u| (transposed reduction) or E_vu |v><u| (direct).
            i,j=(old,ob) if trans else (ob,old)
            if a[i]==0: continue
            previous=move(a,j,i)
            yield previous,old,beta*previous[j]
    V=[]
    W=[]
    for a,b,o in columns(m,w,tx):
        coords=value(a,b,o)
        if Mat(V+[coords]).rank()==len(V): continue
        den=R(fac(a)*fac(b),factorial(m)**2)
        V.append([v*den for v in coords])
        image=[R(0)]*n
        for ap,op,ca in incoming(A,a,o[0]):
            for bp,oq,cb in incoming(B,b,o[1]):
                vec=value(ap,bp,(op,oq))
                for j in range(n): image[j]+=ca*cb*vec[j]
        W.append([v*den for v in image])
        if len(V)==n: break
    assert len(V)==n
    V=Mat(V)
    gram=Mat([[scale(m,x[0])*inner(p,q) if x[0]==y[0] else R(0)
               for x,p in zip(tt,P)] for y,q in zip(tt,P)])
    # Rows of V hold the amplitudes of every chosen vector at pivot keys.
    J=gram*V.solve(Mat(W))
    assert J==J.transpose(), ('J',w,m)
    seed=[R(0)]*n
    for j, t in enumerate(tt):
        if t[0]==0:
            assert t[1]==0 and w in [(2,0,0),(1,1,0)]
            o=(0,0) if w==(2,0,0) else (0,1)
            seed[j]=gs/P[j][(0,0,0),(0,0,0),o]
    return tt,J,V,seed
def first(pairs,g,blocks,target):
    Q={}
    ranks=Counter()
    out={}
    for count,(w,f) in enumerate(sorted(blocks.items())):
        parts={i:form_block(w,A,B,g[i]) for i,(A,B) in enumerate(pairs)}
        keys=[(i,t) for i,v in parts.items() if v for t in v[0]]
        assert f.nrows()==f.ncols()==len(keys) and f==f.transpose()
        J=blockdiag([v[1] for v in parts.values() if v])
        T=blockdiag([v[2] for v in parts.values() if v])
        f=T.transpose()*f*T
        Q[w]=(f,{t:j for j,t in enumerate(keys)})
        seed=Mat([[x] for v in parts.values() if v for x in v[3]])
        if any(seed):
            assert not any((J-f)*seed)
            out[w]=(seed.transpose()*J*seed)[0,0]
        ranks['plus']+=dim(w)*psd(J+f,('plus',w))
        ranks['minus']+=dim(w)*psd(J-f,('minus',w))
        ranks['total']+=dim(w)*len(keys)
        if count%20==0: log('J+Q, J-Q',count+1,w)
    x=out[2,0,0]
    y=out[1,1,0]/2
    t=(y-x)/(x+y)
    assert x+y>0 and t==target and R(1,3)<t<=R(1,2)
    rho_p=(3*t-1)/(3-t)
    assert rho_p>R(25,2097)>0
    log('ranks for sectors in the listed Q weights',ranks)
    log('t=b/a:',t,'p=(3t-1)/(3-t):',rho_p)
    return Q
if __name__=='__main__':
    pairs,g,blocks,target=load(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("d3.json"))
    for l in range(max(a[0] for a,b in pairs)+1):
        assert sum(dim(w)*len(tops(l,w)) for w in weights(l))==9*(l+1)**3
    log('all highest-weight multiplicities complete')
    Q=first(pairs,g,blocks,target)

def pweight(k):
    a,b,o=k
    return plus(sub(a,b),dotlabel(o))

@cache
def desc(l,w,i,word):
    # Poincare-Birkhoff-Witt monomial in E_10, E_20, E_21.
    p=tops(l,w)[i]
    for n,(a,b) in zip(word,((1,0),(2,0),(2,1))):
        for _ in range(n):
            p=action(p,a,b)
    return p
@cache
def span(l,eta):
    """A coordinate solver in weight eta, formed from all PBW descendants."""
    columns=[]
    for w in weights(l):
        left=w[0]-eta[0]
        right=eta[2]-w[2]
        for k in range(min(left,right)+1):
            word=(left-k,k,right-k)
            for i in range(len(tops(l,w))):
                vec=desc(l,w,i,word)
                if vec: columns.append(((w,(l,i),word),vec))
    assert columns
    assert all(pweight(k)==eta for _,p in columns for k in p)
    mon=sorted({k for _,p in columns for k in p})
    T=Mat([[p.get(k,0) for _,p in columns] for k in mon])
    def pivots(matrix):
        m,r=matrix.rref()
        return [next(j for j in range(m.ncols()) if m[i,j]) for i in range(r)]
    cols=pivots(T)
    rows=pivots(T.transpose())
    T=Mat([[T[a,b] for b in cols] for a in rows])
    return [mon[i] for i in rows],T.inv(),[columns[i] for i in cols]
def decompose(l,p):
    eta=pweight(next(iter(p)))
    keys,inv,columns=span(l,eta)
    coeff=inv*Mat([[p.get(k,0)] for k in keys])
    rebuilt=defaultdict(int)
    result=[]
    for c,(label,v) in zip(coeff,columns):
        if not c: continue
        for k,val in v.items(): rebuilt[k]+=c*val
        result.append((*label,c))
    assert {k:v for k,v in rebuilt.items() if v}==p
    return result
@cache
def K(w,a,b):
    # The factor <D_a t,D_b t>/<t,t> is the same in every copy of
    # the irreducible representation with highest weight w.
    l,i=types(w)[0]
    t=tops(l,w)[i]
    return inner(desc(l,w,i,a),desc(l,w,i,b))/inner(t,t)
def flip(w,t):
    """Dual highest weight via exchanging x,y and reversing all labels.
    Split by output o then replace o with p before expanding into Q sectors.
    """
    l,i=t
    groups=defaultdict(dict)
    for (a,b,o),v in tops(l,w)[i].items():
        groups[2-o[0],2-o[1]][b[::-1],a[::-1]]=v
    return {(o,p):decompose(l,{(a,b,p):v for (a,b),v in vec.items()})
            for o,vec in groups.items() for p in O}
def tensor_coeff(a,b):
    """Exact universal coefficients of <a,Q^T_out b> in Q forms.
    The powers s^(m-l) commute with the Lie action, so the transformation
    depends only on harmonic degrees, without extra embedding factors.
    """
    t=defaultdict(int)
    for (o,p),aa in a.items():
        bb=b.get((p,o),())
        for w,x,i,r in aa:
            for v,y,j,s in bb:
                if v==w:
                    t[w,x,y]+=r*s*K(w,i,j)
    return {k:v for k,v in t.items() if v}
def second(pairs,Q):
    # An omitted Q block is zero. For fixed input harmonic degree l, only
    # ordinary weights in weights(l) and their dual analogues can contribute.
    full={w for l in range(max(a[0] for a,b in pairs)+1) for w in weights(l)}
    assert Q.keys()<=full
    active={l for l in range(max(a[0] for a,b in pairs)+1) if set(weights(l)) & Q.keys()}
    dual=sorted({w for l in active for w in weights(l)})
    ranks=Counter()
    log('transposing all nontrivial weights',len(dual),'of',len(full))
    def invariants(w,keys,m):
        gram=Mat(len(keys),len(keys))
        for r,(i,t) in enumerate(keys):
            l=t[0]
            for c,(j,u) in enumerate(keys):
                if i==j and u[0]==l:
                    gram[r,c]=scale(pairs[i][0][0],l)*inner(poly(w,t),poly(w,u))
        A=gram.inv()*m
        return (dim(w)*sum(A[i,i] for i in range(len(keys))),
                dim(w)*sum(A[i,j]*A[j,i] for i in range(len(keys)) for j in range(len(keys))))
    tr,hs=R(0),R(0)
    for w,(m,index) in Q.items():
        t,h=invariants(w,list(index),m)
        tr+=t
        hs+=h
    log('untransposed trace and Hilbert-Schmidt norm computed')
    for count,w in enumerate(dual):
        tt=[t for t in types(w) if t[0] in active]
        vectors={t:flip(w,t) for t in tt}
        coeff={(t,u):tensor_coeff(vectors[t],vectors[u]) for t in tt for u in tt}
        keys=[(i,t) for i,(A,B) in enumerate(pairs) for t in tt if t[0]<=A[0]]
        m=Mat(len(keys),len(keys))
        for r,(i,t) in enumerate(keys):
            for c,(j,u) in enumerate(keys):
                x=R(0)
                for (z,a,b),v in coeff[t,u].items():
                    if z in Q:
                        q,index=Q[z]
                        x+=v*q[index[i,a],index[j,b]]
                m[r,c]=x
        ranks['total']+=len(keys)*dim(w)
        ranks['rank']+=psd(m,('transpose',w))*dim(w)
        t,h=invariants(w,keys,m)
        tr-=t
        hs-=h
        if count%20==0: log('Q transpose',count+1,w)
    assert not tr and not hs
    log('transpose preserves trace and Hilbert-Schmidt norm exactly')
    log('ranks of Q transpose on active sectors',ranks)
if __name__=='__main__':
    second(pairs,Q)
    log('PASS. All Q conditions and qutrit Werner output checked in rational arithmetic.')
