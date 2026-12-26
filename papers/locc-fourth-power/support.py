"""Exact linear and tangent-space checks for Appendix B. Requires SymPy."""
import sympy as sp


def p1(z):
    return sp.Matrix([z,0,0,1])


def p2(z):
    return sp.Matrix([0,z,-1,1])


def q(z):
    return sp.Matrix([1,1,z,0])


F={(0,1):(p1(1),p2(1)), (1,0):(p2(1),p1(1)),
   (0,2):(p1(sp.I),q(1)), (1,2):(p2(sp.I),q(2)),
   (2,1):(q(0),p2(0))}


def forms(M):
    a=(M[3,3]+M[0,3]-M[1,3])/2
    b=M[3,3]-a
    r=M[0,3]-a
    K=M[3,0]-b
    l=M[3,2]+a-K
    k=K-l
    return [a,b,k,l,r]


def tests(M):
    a,b,k,l,r=forms(M)
    return sp.Matrix([M[2,3]+b,M[3,1]-a-k-l,
                      M[0,1]-a-sp.I*k,M[1,0]-b-sp.I*l,
                      M[0,2]+a-sp.I*k+r-M[2,0]-b-l,
                      M[1,2]-2*sp.I*l+r-M[2,1]-l])


def exact_support():
    M=sp.Matrix(4,4,sp.symbols("m0:16"))
    T=tests(M)
    U=T.jacobian(M.reshape(16,1))
    V=U[:4,:]
    assert U.rank()==6 and V.rank()==4
    Z=M
    for j,(a,b) in enumerate(F.values()):
        f=a*b.T
        assert forms(f)==list(sp.eye(5)[:,j])
        assert tests(f)==sp.zeros(6,1)
        assert b==b.conjugate()
        Z=Z-forms(M)[j]*f
    Z=sp.simplify(Z)
    assert Z[:,3]==sp.Matrix([0,0,T[0],0])
    assert sp.simplify(Z[3,:]-sp.Matrix([[0,T[1],0,0]]))==sp.zeros(1,4)
    assert sp.simplify(sp.Matrix([Z[0,1],Z[1,0],Z[0,2]-Z[2,0],
                                 Z[1,2]-Z[2,1]])-T[2:,:])==sp.zeros(4,1)
    print("Exact support codimensions", U.rank(), V.rank())


def real_stack(Z):
    return sp.Matrix.vstack(Z.applyfunc(sp.re),Z.applyfunc(sp.im))


def tangent_rank(A,B,i,j,expected,check_D=False):
    assert A[i]!=0 and B[j]!=0
    assert tests(A*B.T)==sp.zeros(6,1)
    assert tests(A*B.conjugate().T)[:4,:]==sp.zeros(4,1)
    cols=[]
    side=[]
    for idx in (0,1):
        for k in range(4):
            if k==(j if idx else i):
                continue
            for phase in (1,sp.I):
                a,b=sp.zeros(4,1),sp.zeros(4,1)
                (b if idx else a)[k]=phase
                dM=a*B.T+A*b.T
                dN=a*B.conjugate().T+A*b.conjugate().T
                cols.append(real_stack(sp.Matrix.vstack(tests(dM),tests(dN)[:4,:])))
                side.append(real_stack(sp.Matrix([a[3],b[3],dM[0,1],dM[1,0],
                           dM[0,1]-dM[1,0],dM[0,2]-dM[2,0],dM[1,2]-dM[2,1]])))
    mat=sp.Matrix.hstack(*cols)
    assert mat.rank()==expected
    if check_D:
        assert sp.Matrix.vstack(mat,sp.Matrix.hstack(*side)).rank()==expected


def exact_tangents():
    for (i,j),(a,b) in F.items():
        tangent_rank(a,b,3 if i!=2 else 0,3 if j!=2 else 0,12)
    for i in (0,1):
        for t in (0,sp.Rational((-1)**i,2),sp.I,1-sp.I,3):
            z=sp.eye(4)[:,i]+t*sp.eye(4)[:,2]
            tangent_rank(z,z,i,i,10,True)
    z=sp.eye(4)[:,2]
    tangent_rank(z,z,2,2,8,True)
    print("Exact differential ranks checked at 5 auxiliary products, 10 symmetric products and their crossing.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so checks are enabled.')
    exact_support()
    exact_tangents()
    print('OK. These finite checks supplement the analytic proof.')
