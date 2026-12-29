"""Integer interval proof of the seven-question contradiction."""
from math import isqrt
def verify():
    N=1<<30
    def visit(b,n):
        (i,I),(j,J),(k,K)=b
        if 112*(2*I+K)<25*N: return 1,n
        if N+4*I<4*j+k: return 1,n
        xl=3*N-4*I-3*K+4*j
        xh=3*N-4*i-3*k+4*J
        vl=28*i+7*k+28*j-N
        vh=28*I+7*K+28*J-N
        if 5*xh<8*N or vh<0 or vl>14*N: return 1,n
        disc=16*J**2+N*(N+14*K-56*j)
        if disc<0: return 1,n
        smax=(4*(isqrt(2*J**2)+1+isqrt(disc//8)+1)+6)//7
        R=isqrt(I*J*K//N)+1
        U=16*N-1040*i-5510*j-140*k+4000*R
        d=1130*J+71*R
        if 180*smax>=d:
            if 36*U*N+d*d<0:return 1,n
        elif U*N+10*d*smax-900*smax**2<0:return 1,n
        assert n<75,b
        c=max(range(3),key=lambda o:b[o][1]-b[o][0])
        left,right=b[c]
        half=(left+right)//2
        a,h=visit(b[:c]+[(left,half)]+b[c+1:],n+1)
        d,k=visit(b[:c]+[(half,right)]+b[c+1:],n+1)
        return a+d,max(h,k)
    return visit([(0,N)]*3,0)
if __name__=='__main__':
    result=verify()
    assert result==(1801,23)
    print('Certified boxes and maximum depth',result)
