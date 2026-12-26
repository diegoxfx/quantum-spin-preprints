"""Integer checker for V <= 1 in the unitary three-graph game.
Requires the standard library and check_graphs.py on PYTHONPATH.
Run with assertions enabled. No search or floating-point operations.
"""
from itertools import product
from pathlib import Path
import json
from check_graphs import (character, block_terms, positive_definite, price_row,
                          graph, sphere_points, third_unitary, payoff_vector, triangle)

if not __debug__:
    raise RuntimeError('Run without -O or -OO')

# Integer polynomials. T formally stands for the common imaginary increment i*t.
# Treat conjugate pairs (u,U), (p,P), (f,F), (w,W) as separate letters.
class Poly(dict):
    def __add__(self, other):
        if type(other) is int:
            other = {():other}
        out = Poly(self)
        for key, value in other.items():
            total = out.get(key, 0) + value
            if total:
                out[key] = total
            else:
                out.pop(key, None)
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({key:-v for key,v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rmul__(self, other):
        return self * other

    def __mul__(self, other):
        if type(other) is int:
            return Poly({key:other*v for key,v in self.items() if other*v})
        out = {}
        for key,v in self.items():
            for key2,w in other.items():
                mon = tuple(sorted(key+key2))
                out[mon] = out.get(mon, 0) + v*w
        return Poly({k:v for k,v in out.items() if v})

    def __floordiv__(self, n):
        assert all(v % n == 0 for v in self.values())
        return Poly({key:v//n for key,v in self.items()})

    def star(self):
        def conj(x):
            return x.swapcase() if x[0].lower() in 'upfw' else x
        return Poly({tuple(sorted(map(conj,key))):(-1)**key.count('T')*v
                     for key,v in self.items()})

    def twice_real(self):
        return self + self.star()

    def cycle(self):
        out = Poly()
        for shift in range(3):
            def rot(x):
                return x if len(x)==1 else x[0]+str((int(x[1])+shift)%3)
            out += Poly({tuple(sorted(map(rot,key))):v for key,v in self.items()})
        return out

    def on_plane(self):
        out = Poly()
        for key,v in self.items():
            q = Poly({():v})
            for x in key:
                if x=='h2':
                    q = q * Poly({('h0',):-1, ('h1',):-1})
                else:
                    q = q * Poly({(x,):1})
            out += q
        return out


def letter(name):
    # Every degree-one coordinate is scaled uniformly by 400.
    return Poly({(name,):400})


def triple(name):
    return [letter(name+str(i)) for i in range(3)]


N, T = letter('N'), letter('T')
h, s, a, b, g, u, f, p, w = map(triple, ('h','s','a','b','g','u','f','p','w'))
# p_i = P12, f_i = conjugate(X21)-P12, u_i = X12, w_i = X22.
# g_i = (Q11-P11)/2.  a_i = P22-mu_i, b_i = Q22-mu_i.
x = [N+h[i]-(13*s[i])//200 for i in range(3)]
z = [r+T for r in x]
D = [2*N-x[i]-s[i] for i in range(3)]
mu = [D[i]-(a[i]+b[i])//2 for i in range(3)]
P = [mu[i]+a[i] for i in range(3)]
Q = [mu[i]+b[i] for i in range(3)]
c = [2*N-D[i]-g[i]-mu[i] for i in range(3)]
d = [2*N-D[i]+g[i]-mu[i] for i in range(3)]


def herm(upper):
    n = len(upper)
    A = [[None]*n for _ in range(n)]
    for i,row in enumerate(upper):
        assert len(row)==n-i and row[0]==row[0].star()
        for j,v in enumerate(row,i):
            A[i][j],A[j][i] = v,v.star()
    return A


def local_matrix(i):
    # congruence in t,r,u,v coordinates of prices.tex
    return herm([[2*x[i]+s[i], g[i]+T, p[i]+f[i]//2, (-7*u[i])//2],
                 [s[i], f[i]//2, (-9*u[i])//2],
                 [P[i]//2, w[i]//2], [Q[i]//2]])


def ppt_blocks():
    for signs in product([1], [-1,1], [-1,1]):
        groups = {}
        words = [''.join(q) for q in product('truv',repeat=3) if 'r' in q]
        top = ''.join('u' if sign==1 else 'v' for sign in signs)
        words.append(top+'-'+top.translate(str.maketrans('uv','vu')))
        for word in words:
            groups.setdefault(character(word[:3],signs),[]).append(word)
        for words in groups.values():
            yield signs,words


def check_hits(data):
    table = []
    for signs,words in ppt_blocks():
        start = len(table)
        table.extend(block_terms(signs,words))
        positive_definite(len(words), data['ppt'][start:len(table)])
    Z = data['Z']
    assert len(table)==len(data['ppt'])==440 and len(Z)==253
    positive_definite(22,Z)
    k1,k2 = data['projection']
    assert min(k1,k2)>=0
    for U,V in product(sphere_points(),repeat=2):
        unit = (U,V,third_unitary(U,V))
        m = U[2]*V[2]
        # alpha_i = alpha_num[i]/m
        alpha_num = [(q[2]-q[0][0])*(m//q[2]) for q in unit]
        A = sum(alpha_num)
        B = sum(alpha_num[i-1]*alpha_num[i] for i in range(3))
        raw = price_row([graph(q) for q in unit], table)
        lhs = sum(v*r for v,r in zip(data['ppt'],raw))+8*(m*k1*A+k2*B)
        q = payoff_vector(U,V)
        rhs = 32*m*m*data['den']+sum((4 if i==j else 8)*q[i]*q[j]*v
                                      for (i,j),v in zip(triangle(22),Z))
        assert lhs==rhs
    return table


def abs2(q):
    return q*q.star()


def proof_terms(data, low):
    # Nonnegative scalar factors and linear words.
    pos = {'N':N, 'L':(1 if low else -1)*((27*N)//20-sum(mu))}
    words = {'one':Poly({():1}),'T':T}
    for label,values in [('s',s),('a',a),('b',b),('m',mu),('c',c),('d',d)]:
        pos.update({label+str(i):v for i,v in enumerate(values)})
    words.update(pos)
    for label,values in [('h',h),('g',g),('u',u),('f',f),('p',p)]:
        words.update({label+str(i):v for i,v in enumerate(values)})

    # Matrices are positive by compression of the input effects or their
    # diagonal blocks minus the fixed lower bound mu_i I.
    matrices = {tag:[[v]] for tag,v in pos.items()}
    matrices.update({
        'ru': herm([[2*s[0],9*u[0]],[Q[0]]]),
        'qu': herm([[d[0],8*u[0]],[b[0]]]),
        'rf': herm([[2*s[1],f[1]],[P[1]]]),
        'pp': herm([[c[1],p[1]],[a[1]]]),
        'rG': herm([[2*s[0],g[0]-s[0]-T],[c[0]+mu[0]]]),
        'rH': herm([[2*s[0],g[0]+s[0]-T],[d[0]+mu[0]]]),
        'rAvg': herm([[2*s[0],g[0]-T],[2*N-D[0]-s[0]//2]]),
        'wideU': herm([[2*s[0],g[0]-s[0]-T,-9*u[0]],
                       [c[0]+mu[0],u[0]],[Q[0]]]),
        'wideF': herm([[2*s[1],g[1]-s[1]-T,f[1]],
                       [c[1]+mu[1],p[1]],[P[1]]])
    })
    minors = {'t2':abs2(T),'normu':abs2(u[0]),
              'first':s[0]*(2*x[0]+s[0])-abs2(T)-abs2(g[0])}
    for name in ('ru','qu','rf','pp'):
        A = matrices[name]
        minors[name] = A[0][0]*A[1][1]-abs2(A[0][1])

    def matrix(tag):
        if isinstance(tag,str):
            return matrices[tag]
        wt,left,right,swap = tag
        assert left in ('ru','qu') and right in ('rf','pp') and swap in (0,1)
        J,K = matrices[left],matrices[right]
        # 2x2 determinant test; the off-diagonal has modulus at most
        # the product of those of J and K, even after the diagonal swap.
        cross = (J[0][1]*K[1][0]).twice_real()//2
        w0 = pos[wt]
        return herm([[w0*J[swap][swap]*K[0][0], w0*cross],
                     [w0*J[1-swap][1-swap]*K[1][1]]])

    total = Poly()
    for factors,weight in data['linear']:
        assert weight>=0
        if len(factors)==3:
            r0,r1,r2 = factors
            total += weight*pos[r0]*pos[r1]*pos[r2]
        else:
            r0,r1 = factors
            total += weight*pos[r0]*minors[r1]
    for tag,indices,raw in data['sos']:
        mat = matrix(tag)
        n = len(indices)
        assert n>0 and len(raw)==n*(n+1)//2
        # Raw coefficients count the conjugate off-diagonal pair together.
        positive_definite(n,[(2 if i==j else 1)*v for (i,j),v in zip(triangle(n),raw)])
        for (i,j),v in zip(triangle(n),raw):
            k,left = indices[i]
            l,right = indices[j]
            total += v*words[left].star()*mat[k][l]*words[right]
    return total.cycle()


def main(low):
    name = 'low' if low else 'high'
    data = json.loads(Path(__file__).with_name(name+'.json').read_text())
    assert type(data['den']) is int and data['den']>0
    for key in ['ppt','Z','projection']:
        assert all(type(q) is int for q in data[key])
    assert all(type(v) is int for _,v in data['linear'])
    assert all(type(v) is int for _,_,raw in data['sos'] for v in raw)
    table = check_hits(data)
    # Strict terms used for the equality characterization.
    linear = {tuple(k): w for k,w in data["linear"]}
    for label in "abcdm":
        assert linear[(label+"0", "t2")] > 0
        assert any(tag==label+"0" and ids==[[0,"h0"],[0,"h1"]]
                   for tag,ids,raw in data["sos"])
    assert linear[("N","s0","s1")]>0
    for j in "12":
        for label in "abcd":
            assert linear[("N","s0",label+j)] > 0
    if low:
        assert linear[("N","N","s0")]>0
    M = [local_matrix(i) for i in range(3)]
    # Twice the price before taking its real part and averaging over cycles.
    price = sum(v*sum(c0*M[0][a0][b0]*M[1][a1][b1]*M[2][a2][b2]
                      for c0,(a0,b0),(a1,b1),(a2,b2) in line)
                for line,v in zip(table,data['ppt']))
    k1,k2 = data['projection']
    proj = (k1*s[0]*mu[1]*mu[2]+k2*s[0]*s[1]*mu[2]).cycle()
    v = [(p[i]+f[i]).star() for i in range(3)]
    trace = (z[0]*z[1]*z[2]+w[0]*w[1]*w[2]
             +(u[0]*v[1]*z[2]+v[0]*u[1]*w[2]).cycle())
    diff = (3*data['den']*(2*N*N*N-trace)-price.cycle()
            -3*proj-3*proof_terms(data,low))
    # Real parts, then restriction to h0+h1+h2=0.
    assert not diff.twice_real().on_plane()
    print(name, 'OK:', len(table), 'PPT entries, 196 hits,',
          len(data['linear']), 'scalar terms,', len(data['sos']), 'matrix terms')


if __name__=='__main__':
    main(True)
    main(False)
