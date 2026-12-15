"""Finite protocols III and IV. Local effects in Q(sqrt(2)), tail bounds with Arb."""
from check import State, R, S, kl, h, need, box, fmt, LN2
from flint import fmpq_mat
from itertools import product, permutations
import math

A = S-1
B = A/S
alpha = 4*A*A
beta = alpha/S
gamma = alpha/4
eta = 2/(1+(1-(2*B)**2).sqrt())

def effects():
    """Build all real stars. Average outer products in integer pairs using integer coefficients."""
    # A common denominator 2: a=2*(sqrt(2)-1)/2, b=(2-sqrt(2))/2.
    # Orbit of four centers, four signs. x,y normalized. For projectors
    # on xy use products of four amplitudes, odd powers cancel in the sum.
    K = [[1,1],[-1,1]]
    H = [[0]*4 for _ in range(4)]
    for i,j in product(range(2),repeat=2):
        H[i][2+j] = H[2+j][i] = K[i][j]
    def unit_vectors(c,s,t):
        leaves = [j for j in range(4) if H[c][j]]
        x,y=[0]*4,[0]*4
        x[c]=y[c]=1
        for i,sign in zip(leaves,(s,t)):
            x[i]=sign
            y[i]=-H[c][i]*sign
        return x,y
    # Track the monomials by powers of sqrt(a), sqrt(b); all odd powers cancel.
    for who in range(2):
        for i,j in product(range(4),repeat=2):
            z=[0]*3
            for c,s,t in product(range(4),(1,-1),(1,-1)):
                v=unit_vectors(c,s,t)[who]
                z[(i==c)+(j==c)] += v[i]*v[j]
            need(z==([8,0,4] if i==j else [0,0,0]),'one-way marginal')
    I=fmpq_mat(16,16)
    DP=fmpq_mat(16,16)
    DQ=fmpq_mat(16,16)
    HP=fmpq_mat(16,16)
    HQ=fmpq_mat(16,16)
    for i,j in product(range(4),repeat=2):
        t=i*4+j
        I[t,t]=1
        if i==j: DP[t,t]=1
        if H[i][j]:
            DQ[t,t]=1
            HP[5*i,5*j]=H[i][j]
            HQ[t,j*4+i]=H[i][j]
    need(HP**2==2*DP and HQ**2==DQ and HP*HQ==fmpq_mat(16,16),'spectral identities')
    T=[fmpq_mat(16,16) for _ in range(5)]
    for i,j,k,l in product(range(4),repeat=4):
        for c,s,t in product(range(4),(1,-1),(1,-1)):
            x,y=unit_vectors(c,s,t)
            r=(i==c)+(j==c)+(k==c)+(l==c)
            T[r][i*4+j,k*4+l]+=x[i]*y[j]*x[k]*y[l]
    need(T[1]==T[3]==fmpq_mat(16,16),'odd powers')
    # Divide by a^2. Since b=a/sqrt(2), the orbit sum with weights 1/4
    # equals 2(DP-HP/sqrt(2)) + sqrt(2)(DQ-HQ) + D0.
    need((T[4]+T[0]/2)/4==I+DP-DQ,'rational part')
    need(T[2]/8==DQ-HQ-HP,'irrational part')
    # Return protocol matrices X=sqrt(a) I +sqrt(b) T, Y=sqrt(a) I -sqrt(b) J.
    J=fmpq_mat([[H[i][j]*(1 if i<2 else -1) for j in range(4)] for i in range(4)])
    T=fmpq_mat([[abs(H[i][j])*(1 if i<2 else -1) for j in range(4)] for i in range(4)])
    E=fmpq_mat([[int(i==j) for j in range(4)] for i in range(4)])
    W=fmpq_mat([[int(i==j^1) for j in range(4)] for i in range(4)])
    need(J==-J.transpose() and T==-T.transpose() and J*J.transpose()==2*E
         and T*T.transpose()==2*(E+W) and W**2==E,'return POVM')
    need(R('.48528')<beta<R('.48529') and R('.536')<eta*beta<R('.537')
         and eta*alpha<1,'return gap')
    need((2*A+(1-A)-S).contains(0),'four-stage weight')
    need(R('.68629')<S*beta<R('.68630') and S*alpha<1,'four-stage bound')
    print('one way',fmt(beta,16),'with return',fmt(eta*beta,16),'four stages',fmt(S*beta,16),'PPT/SEP',fmt(1/S,16))

# x=number of test copies. k=maximum number of clicks.
# l=key input, quotas, tau, a, c, q0, minimum honest q, maximum honest click prob.
PARAMS=(
  (240000,330,510000,(129000,34900,11400,4900),48,'.2119','.9797','.5486','.58318','.001037'),
  (300000,608,700000,(177500,48000,15650,6700),63,'.2336','.9747','.5515','.58228','.00166')
)

def certify(index,params):
    nx,k,n0,quota,tau,cap,c,q0,q,u=params
    cap,c,q0,q,u=map(R,(cap,c,q0,q,u))
    m=quota[-1]; n=1<<len(quota); N=nx+n0
    x=beta*q0*(1-c)/2
    y=1/(1+(q0/(1-q0))**n)
    z=(1-c**n)/2
    need(0<u<R(k)/nx<x<1 and 0<R(tau)/m<y<1 and 0<z<cap<R('.5'),'tail directions')
    need(R('.5')<q0<q<1 and 0<c<1 and n==16 and m.bit_length()==13,'design')
    b=(nx*kl(R(k)/nx,x),m*kl(R(tau)/m,y),(m-tau)*kl(cap,z))
    bad=256*N*N*sum((-v).exp() for v in b)
    rest=(m-tau)*(1-h(cap))-m.bit_length()*tau-60-512
    eps=2*bad.sqrt()+R(2)**-59+(-(1+rest)*LN2).exp()
    honest=[nx*kl(R(k)/nx,u)]
    prev=n0
    for limit in quota:
        total=prev//2
        accept=q*q+(1-q)**2
        need(0<limit<total*accept,'quota')
        honest.append(total*kl(R(limit)/total,accept))
        prev=limit
        q=q*q/accept
    need(0<m*(1-q)<tau,'final tail')
    honest.append(m*kl(R(tau)/m,1-q))
    failure=sum((-v).exp() for v in honest)
    shots=(950000,1250000)[index]
    keep=R('.95')**4
    need(N<shots*keep,'independent loss')
    loss=shots*kl(R(N)/shots,keep)
    need(loss>850 and failure+(-loss).exp()<R('.000041'),'honest failure with losses')
    need(eps<R('6.3e-13') and rest>40,'secrecy')
    print('protocol',index+3,'N',N,'exponents',*(fmt(v,10) for v in b),
          'surplus',fmt(rest),'security',fmt(eps),'failure',fmt(failure),'loss exponent',fmt(loss))

def model(t,k):
    s=State(t,k)
    mean=s.q*s.x+S*s.p*s.u
    # Use 1/D for the zero mass.
    click=alpha*s.p*(1-s.u)/2+beta*s.q*(1-s.x)/2+gamma/s.D
    return s,mean,click

def robust():
    for j,params in enumerate(PARAMS):
        qmin,umax=map(R,params[-2:])
        delta=R(('.0001','.001')[j])
        s,_,u=model('3.678','.16')
        need(s.q-delta>qmin and u+alpha*delta<umax,'nominal perturbation')
        # Cover the same temperature-coupling rectangle for both protocols.
        for i,l in product(range(512),range(16)):
            t=R('3.676')+R('.004')*box(i,i+1)/512
            k=R('.15999')+R('.00002')*box(l,l+1)/16
            s,mean,u=model(t,k)
            de=R('.00002')
            need(s.margin0>S*de and s.margin1>S*de and s.margin2>S*de,'robust PPT')
            need(s.q-de>qmin and u+alpha*de<umax,'robust key')
            # Independent local depolarization on the nominal Gibbs state in this rectangle.
            # Write the quartic polynomial in h=1-visibility^2 to avoid interval cancellation.
            e=R(('.0001','.0015')[j])
            h0=R(0).union(1-(1-e)**2)
            dv=beta*mean/2
            noisy=u+(R('.5')-2*u-dv)*h0+(u-R('.25')+dv)*h0*h0
            qq=R('.5')+(s.q-R('.5'))*(1-h0)**2
            need(qq>qmin and noisy<umax,'local depolarization rectangle')
    print('PPT margins, independent perturbations and local depolarization boxes verified')

if __name__=='__main__':
    effects()
    for i,p in enumerate(PARAMS):certify(i,p)
    robust()
    print('PASS')
