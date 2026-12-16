from check_global_phase import *
def trial_adj(N):
 x=rng.normal(size=(N,4,3))
 x=x/np.maximum(1,norm(x,axis=-1,keepdims=True)/.93)
 a=(1-norm(x,axis=-1)**2)**-.5
 K=a[...,None,None]*(I+spin(x))
 d=rng.exponential(3,size=N); gamma=np.sqrt(1+d*d)
 G=gamma[:,None,None]*I+d[:,None,None]*s[2]
 M=inv(G+I)*np.sqrt(2*(gamma+1))[:,None,None]
 n=w(K);m=tau(K@G[:,None]@K)
 A,D,C,B=(K[:,i] for i in range(4))
 def trans(x):return x.swapaxes(-1,-2)
 u=[A,-trans(inv(C)@M),C,trans(inv(A)@M)]
 v=[D,trans(inv(D)@M),B,trans(inv(B)@M)]
 Y=[dagger(y)@t for y,t in zip(u,v)]
 cross=-tau(q(Y[0])@trans(Y[1])@Y[2]@trans(q(Y[3])))
 direct=tau(q(A@D)@inv(D)@inv(G)@B@q(B@G@A))
 check(direct,cross)
 budget=np.sqrt(2*gamma*(n*m)[:,[0,1,3]].prod(axis=1))
 H,Z,W=A@A,D@D,B@B
 h,z,w0=(np.abs(t[:,0,1]) for t in (H,Z,W))
 k=2*gamma*gamma-1
 ex=tau((H+inv(Z))@inv(G)@(W+inv(G)@inv(H)@inv(G))@G)/4
 check(ex,direct)
 prod=np.sqrt((1+h*h)*(1+z*z)*(1+w0*w0))
 L=np.sqrt(gamma*(1+gamma)**3)/2
 assert np.min(cross-(3+k*(1-h*z-z*w0-w0*h))/4)>-1e-6
 assert np.min(budget-L*prod)>-1e-6
 assert np.min(budget+cross)>1+np.sqrt(2)-1e-6
 print('observed minimum',np.min(budget+cross))
if __name__=='__main__':trial_adj(10000)
