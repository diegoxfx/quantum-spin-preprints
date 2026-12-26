// Certified infeasibility using a dyadic interval LP and a rational dual test.
// The floating-point simplex suggests nonnegative combinations only.
#include <stdio.h>
#include <stdlib.h>
using I=long long;using Z=__int128;
static_assert(sizeof(I)>=8 && sizeof(Z)>=16 && (Z(-3)>>1)==-2,"wide signed arithmetic with arithmetic right shift required");
constexpr int BITS=25,N=34,M=560;constexpr I K=I(1)<<BITS;
inline I mn(I a,I b){return a<b?a:b;}
inline I mx(I a,I b){return a>b?a:b;}
inline I ck(Z v){if(v<-(Z(1)<<59)||v>(Z(1)<<59))__builtin_trap();return (I)v;}
inline I lo(Z v){return ck(v>>BITS);}
inline I hi(Z v){return ck((v+K-1)>>BITS);}
struct T{
 I a,b;
 T()=default;T(int n):a(I(n)*K),b(a){}
 T(I l,I u):a(l),b(u){if(a>b)__builtin_trap();}
 T operator-()const{return T(-b,-a);}
};
inline T pt(I l){return T(l,l);}
inline T operator+(T x,T y){return T(ck(Z(x.a)+y.a),ck(Z(x.b)+y.b));}
inline T operator-(T x,T y){return T(ck(Z(x.a)-y.b),ck(Z(x.b)-y.a));}
inline T operator*(T x,T y){
 if((x.a==0&&x.b==0)||(y.a==0&&y.b==0))return T(0);
 if(x.a>=0){
   if(y.a>=0)return T(lo(Z(x.a)*y.a),hi(Z(x.b)*y.b));
   return T(lo(Z(x.b)*y.a),hi(Z(y.b>0?x.b:x.a)*y.b));
 }
 if(y.a>=0)return y*x;
 if(x.b<=0)return (-x)*(-y);
 if(y.b<=0)return (-y)*(-x);
 return T(mn(lo(Z(x.a)*y.b),lo(Z(x.b)*y.a)),mx(hi(Z(x.a)*y.a),hi(Z(x.b)*y.b)));
}
inline T operator/(T x,T y){
 if(y.a<=0||x.a<0)__builtin_trap();
 return T(ck((Z(x.a)*K)/y.b),ck((Z(x.b)*K+y.a-1)/y.a));
}
inline T cap(T x,I m){return T(mn(x.a,m),mn(x.b,m));}
inline T top(T x){return pt(x.b);}
inline T low(T x){return pt(x.a);}
struct E{
 T x[N+1];
 E(){for(auto &t:x)t=T(0);}
};
inline E unit(int i){E a;a.x[i]=T(1);return a;}
inline E operator+(const E&x,const E&y){E z;for(int i=0;i<=N;i++)z.x[i]=x.x[i]+y.x[i];return z;}
inline E operator-(const E&x,const E&y){E z;for(int i=0;i<=N;i++)z.x[i]=x.x[i]-y.x[i];return z;}
inline E operator*(T t,const E&x){E z;for(int i=0;i<=N;i++)z.x[i]=t*x.x[i];return z;}
inline E operator-(const E&x){return E()-x;}
inline double ab(double x){return x<0?-x:x;}
struct Data{
 I stats[16],box[6];double score,vars[42];
};
struct Box{I l[3],h[3];};
struct LP{
 I a[M][N+1];int n;
 double d[M+1][N+2],norm[M],ans[N+1];
 int bas[M],non[N+1],piv;
 Data* log;
 void add(const E&v){
   if(n>=M)__builtin_trap();
   for(int k=0;k<=N;k++)a[n][k]=v.x[k].b;
   ++n;
 }
 void geo(const E&x,const E&u,const E&v,int k,int end,int step){
   for(int j=k;j<=end;j+=step){
      T h=pt(j*(K/32));add((h*h)*u+v-(h+h)*x);
   }
 }
 bool dual(){
   // Nonbasic slacks give a list of rows and weights. Round the weights.
   Z v[N+1]={};
   for(int j=0;j<=N;j++)if(non[j]>N&&d[n][j]>0.){
     int i=non[j]-N-1;
     double w=d[n][j]/norm[i]*double(1LL<<34);
     if(!(w>0&&w<double(1LL<<44)))continue;
     I p=(I)w;
     for(int k=0;k<=N;k++)v[k]+=Z(p)*a[i][k];
   }
   Z err=0;
   // Integer upper bounds on all 34 nonnegative coordinates.
   for(int k=0;k<N;k++)if(v[k]>0)err+=v[k]*(k<3?104:k<6?51:k<9?104:k==9?1:k==10?26:k<13?300:k<16?73:k<19?31000:k<22?104:k<25?20:k<28?300:k<31?8:k<33?160:2);
   return v[N]+err<0;
 }
 int previous[3][N+1]={};
 bool seeded[3]={};
 double simplex(int sd){
   ++log->stats[2];
   for(int i=0;i<n;i++){
      double r=0;
      for(int j=0;j<=N;j++)r+=ab(double(a[i][j])/K);
      norm[i]=r+=.05;
      double z=1./(K*r);
      for(int j=0;j<N;j++)d[i][j]=-a[i][j]*z;
      d[i][N]=1;d[i][N+1]=2.+a[i][N]*z;
      bas[i]=N+1+i;
   }
   for(int j=0;j<=N;j++){d[n][j]=0;non[j]=j;}
   d[n][N]=-1;d[n][N+1]=0;
   auto change=[&](int row,int col){
      int tmp=non[col];non[col]=bas[row];bas[row]=tmp;
      double v=1./d[row][col];d[row][col]=1.;
      for(int j=0;j<=N+1;j++)d[row][j]*=v;
      for(int i=0;i<=n;i++)if(i!=row&&d[i][col]!=0){
         double h=d[i][col];d[i][col]=0.;
         for(int j=0;j<=N+1;j++)d[i][j]-=h*d[row][j];
      }
   };
   if(seeded[sd]){
      bool stay[N+1]={};
      for(int j=0;j<=N;j++)if(previous[sd][j]<=N)stay[previous[sd][j]]=true;
      for(int j=0;j<=N;j++)if(previous[sd][j]>N&&previous[sd][j]<=N+n){
        int row=previous[sd][j]-N-1, col=-1;
        double best=1.e-8;
        for(int k=0;k<=N;k++)if(non[k]<=N&&!stay[non[k]]&&ab(d[row][k])>best){
          col=k;best=ab(d[row][k]);
        }
        if(col>=0)change(row,col);
      }
      double aux[N+1];
      for(int j=0;j<=N;j++)aux[j]=(d[n][j]>1.e-5?d[n][j]:1.e-5);
      for(piv=0;piv<80;piv++){
         int row=-1,col=-1;
         double z=-1.e-9,r=1.e100;
         for(int i=0;i<n;i++)if(d[i][N+1]<z){row=i;z=d[i][N+1];}
         if(row<0)break;
         for(int j=0;j<=N;j++)if(d[row][j]<-1.e-9){
            double ratio=-aux[j]/d[row][j];
            if(ratio<r){r=ratio;col=j;}
         }
         if(col<0){piv=80;break;}
         double v=aux[col];aux[col]=0;
         change(row,col);
         for(int j=0;j<=N;j++)aux[j]-=v*d[row][j];
      }
      for(;piv<80;piv++){
         int row=-1,col=-1;
         double z=-1.e-9,r=1.e100;
         for(int j=0;j<=N;j++)if(d[n][j]<z){col=j;z=d[n][j];}
         if(col<0)break;
         for(int i=0;i<n;i++)if(d[i][col]>1.e-9){
            double ratio=d[i][N+1]/d[i][col];
            if(ratio<r){r=ratio;row=i;}
         }
         if(row<0){piv=80;break;}
         change(row,col);
      }
      log->stats[10]++;
      log->stats[11]+=piv;
      if(piv>=80){seeded[sd]=false;return simplex(sd);}
   }else for(piv=0;piv<750;piv++){
      int col=-1,row=-1;double z=-1.e-10,r=1.e100;
      for(int j=0;j<=N;j++){double merit=d[n][j]*(non[j]<9?3.:non[j]==N?6.:non[j]>10&&non[j]<N?7.:1.);if(merit<z){col=j;z=merit;}}
      if(col==-1)break;
      for(int i=0;i<n;i++)if(d[i][col]>1.e-10){
         double t=d[i][N+1]/d[i][col];
         if(t<r){r=t;row=i;}
      }
      if(row<0)break;
      int tmp=non[col];non[col]=bas[row];bas[row]=tmp;
      double v=1./d[row][col];d[row][col]=1.;
      for(int j=0;j<=N+1;j++)d[row][j]*=v;
      for(int i=0;i<=n;i++)if(i!=row&&d[i][col]!=0){
         double h=d[i][col];d[i][col]=0.;
         for(int j=0;j<=N+1;j++)d[i][j]-=h*d[row][j];
      }
   }
   log->stats[3]+=piv;
   seeded[sd]=true;
   for(int j=0;j<=N;j++)previous[sd][j]=non[j];
   double res=d[n][N+1]-2.;
   if(dual()){++log->stats[4];return -1.;}
   for(int j=0;j<=N;j++)ans[j]=0;
   for(int i=0;i<n;i++)if(bas[i]<=N)ans[bas[i]]=d[i][N+1];
   return res>=0?res:1.-res;
 }

 bool solve(const Box& box,int orient,Box &band,int mode){
   ++log->stats[0];
   T Y(box.l[0],box.h[0]),u(box.l[1],box.h[1]),p(box.l[2],box.h[2]);
   // scale y0 is largest, u=y_mid/y0, p=y_min/y_mid
   T one(1),L=1+p+u*p,V=1+u+u*p,v=Y/V;
   auto span=[](T x,T y){return T(x.a,y.b);};
   T ul=low(u),uh=top(u),pl=low(p),pu=top(p);
   T Ll=1+pl+ul*pl,Lu=1+pu+uh*pu,Vl=1+ul+ul*pl,Vu=1+uh+uh*pu;
   T vl=low(Y)/Vl,vu=top(Y)/Vu;
   T S=span(vl*vl*ul*Ll,vu*vu*uh*Lu);
   T D=span(vl*vl*vl*ul*ul*pl,vu*vu*vu*uh*uh*pu);
   T t=span(vl*ul*pl/Ll,vu*uh*pu/Lu);
   T sigma=cap(span(Vl*pl/(Ll*Ll),Vu*pu/(Lu*Lu)),(K+2)/3);
   T K0=sigma/Y;
   I m0=mx(mx(K/5,4*Y.a/9),mx(8*(Y+S+D).a/25,(Y-17*D).a/2-1));
   I m1=mn(K,mn((2*Y.b+2)/3,((Y+80*D).b+1)/2));
   for(int ss=1;ss<=11;ss++){
     T v=pt(ss*K/16);
     T left=Y-top(D)/(2*v);
     if(left.a>0)m0=mx(m0,(left/(2+v)).a);
     m1=mn(m1,((top(Y)+top(D)/(2*v))/(2-v)).b);
   }
   m0=mx(m0,3*(1+Y+S+D).a/20);
   if(m0<=K)for(int ss=0;ss<5;ss++){
     T e=1-pt(K/2)*pt(m0);
     m0=mx(m0,(Y+S+D+1-e*e*e).a/4);
     if(m0>K)break;
   }
   if((Y+S+D).a>4*K||m0>m1){++log->stats[1];return true;}
   int im=1+orient,is=2-orient;
   T y[3],w[3],r[3],h[3],l[3],ph[3][3];
   y[0]=v;y[im]=span(low(Y)*ul/(1+ul+ul*pu),top(Y)*uh/(1+uh+uh*pl));y[is]=span(vl*ul*pl,vu*uh*pu);
   w[0]=span(ul*pl/Ll,uh*pu/Lu);w[im]=span(pl/(1+pl+uh*pl),pu/(1+pu+ul*pu));w[is]=one/L;
   r[0]=p/(L*(1+p));r[im]=u*p/(L*(1+u*p));r[is]=u*p/(L*(1+u));
   h[0]=y[is]/(1+p);h[im]=y[is]/(1+u*p);h[is]=y[im]/(1+u);
   for(int i=0;i<3;i++)l[i]=y[i]*h[i];
   ph[im][0]=one/(1+p);ph[is][0]=p/(1+p);
   ph[0][im]=one/(1+u*p);ph[is][im]=u*p/(1+u*p);
   ph[0][is]=one/(1+u);ph[im][is]=u/(1+u);
   E o=unit(N),a0[3],b[3],z[3],A,Cb;
   for(int i=0;i<3;i++){a0[i]=unit(i);b[i]=unit(i+3);z[i]=unit(i+6);A=A+a0[i];Cb=Cb+b[i];}
   E c=unit(9),e=unit(10);
   T hf=pt(K/2);
   E q=hf*(A+Cb+o+c+e);
   E g[3],gs;for(int i=0;i<3;i++){g[i]=unit(13+i)-unit(22+i);gs=gs+g[i];}
   E H[3],R[3],Q[3],r2[3],v2[3],corr[3],p2[3],T2,J,dlt=unit(33);
   for(int i=0;i<3;i++){
      r2[i]=unit(25+i);v2[i]=unit(28+i);
      T2=T2+r2[i];J=J+v2[i];
   }
   corr[0]=unit(31)-v2[0];corr[1]=unit(32)-v2[1];corr[2]=hf*(T2+dlt)-J-corr[0]-corr[1];
   E zeta=pt(K/4)*(T2-dlt),mass=q+zeta-A,m=hf*(Y*o+D*mass);
   for(int i=0;i<2;i++)H[i]=unit(11+i)-a0[i]-o-hf*b[i+1]+hf*g[i+1];
   H[2]=2*q+c+J-H[0]-H[1];
   for(int i=0;i<3;i++){
      p2[i]=hf*(T2-r2[i])-v2[i];
      R[i]=(1-w[i])*o+t*(H[i]-Cb+b[i]-c-r2[i]+corr[i]);
      Q[i]=w[i]*o+t*(q+zeta-p2[i]-b[i]);
   }
   T maxL[3],mhi=pt(m1);
   I big=0;
   for(int i=0;i<3;i++){maxL[i]=pt(mn(K-m0,mn(32*l[i].b,15*y[i].b)));big=mx(big,maxL[i].b);}
   for(int i=0;i<3;i++){
     int j=(i+1)%3,k=(i+2)%3;
     I mul=(((1-pt(band.l[j]))*(1-pt(band.l[k])))).b;
     if(mul<m0)return true;
     band.h[i]=mn(band.h[i],mn(maxL[i].b,K-(pt(m0)/pt(mul)).a));
     if(band.l[i]>band.h[i])return true;
   }
   big=mx(band.h[0],mx(band.h[1],band.h[2]));
   auto test=[&](int split){
      I before=m0;
      if(split==1)m0=mx(m0,(low(Y)+hf*low(D)).a/2);
      T old=mhi; if(!split)mhi=pt(mn(old.b,((top(Y)+hf*top(D))*hf).b));
      if(m0>mhi.b)return true;
      n=0;
      T lm[3],zmax[3];E p0;
      for(int i=0;i<3;i++){
         lm[i]=pt(band.h[i]);
         add(l[i]*z[i]-pt(band.l[i])*o);
         I bound=mn(15*K,32*h[i].b);
         if(y[i].a>0)bound=mn(bound,(lm[i]/low(y[i])).b);
         zmax[i]=pt(bound);
         p0=p0+l[i]*z[i];
      }
      if(split==1)add(mass-hf*o);else if(split==0)add(hf*o-mass);else add(o);

      add(32*o-A);add(4*o-Cb-4*c-2*e-gs-2*J);add(m-pt(m0)*o);add(mhi*o-m);add(o-m);add(m-2*D*q);
      add((pt(9*K/4))*m-S*(R[0]+R[1]+R[2]));
      I zroot=0;
      for(I bit=K/2;bit;bit/=2){
        I e=zroot+bit;
        if((pt(e)*pt(e)*pt(e)).b<=m0)zroot=e;
      }
      T coeff=low((1+pt(zroot)+pt(zroot)*pt(zroot))/T(3));
      T gbound=low(1-pt(big)+pt(big)*pt(big)/T(3));
      add(o-m-pt(mx(coeff.a,gbound.a))*p0);
      add(2*c-dlt);add(54*c+37*J-T2);
      add(3*o-t*(3*Cb+T2)-(R[0]+R[1]+R[2]));
      add(Q[0]+Q[1]+Q[2]-5*t*(q-c));
      add(o+t*(2*c-Cb-2*q-2*zeta));
      geo(t*(q+zeta),sigma*o+(t*t)*mass,c-hf*dlt,12,60,8);
      geo(2*q+c+J,2*A,Cb+6*o-gs,16,48,6);
      for(int i=0;i<3;i++){
        int j=(i+1)%3,k=(i+2)%3;
        add(R[k]);
        geo(Q[k],R[i],R[j],16,64,16);
        E ai=y[i]*o-D*a0[i];
        E aii=2*ai-S*R[i]-D*r2[i];
        for(int ss=1;ss<=19;ss+=2){
          T hth=pt(ss*K/2);
          add(aii-D*((2*hth)*(H[i]-c+corr[i])-(hth*hth)*(2*c-dlt)));
        }
        for(int ss=1;ss<=15;ss+=2){
          T v=pt(ss*K/8);
          add(aii+v*(v*m-2*ai));
        }
        add(corr[k]+v2[k]);
        add(28*c+19*J-corr[k]-v2[k]);
        add(r2[i]+r2[j]-corr[k]);add(r2[i]+r2[j]+corr[k]);
        add(J-pt(K*3/4)*2*v2[k]);
        add(2*m-y[k]*o+D*(a0[k]-2*q+2*c));
        geo(p2[k],r2[i],r2[j],16,64,16);add(r2[i]+r2[j]+2*p2[k]);
        add(m-S*R[k]-D*r2[k]);
        add(b[k]-h[k]*z[k]);add(A-z[k]);
        add(w[k]*o-t*b[k]);add(m-S*R[k]);
        add(lm[k]*o-l[k]*z[k]);add(o-m-l[k]*z[k]);
        add(a0[k]+hf*b[i]+o-hf*g[i]+H[k]);
        E ag=unit(13+i)+unit(22+i);
        add(2*o+b[i]-ag);
        geo(ag,o-c,3*o+c+2*b[i],48,144,24);
        for(int s=2;s<=7;s+=2){
          T th(s);
          add((th*th-1)*(y[k]*b[k]-l[k]*z[k])+2*y[k]*(a0[j]-ph[j][k]*z[k])+(1-lm[k])*(4*o-2*th*ag));
          add((th*th-1)*(y[j]*b[j]-l[j]*z[j])+2*y[j]*(a0[k]-ph[k][j]*z[j])+(1-lm[j])*(4*o-2*th*ag));
        }
        for(int s=2;s<=8;s+=3){
          T th(s);
          add(y[k]*((th*th-1)*b[k]+2*a0[j])+4*o-2*th*ag);
          add(y[j]*((th*th-1)*b[j]+2*a0[k])+4*o-2*th*ag);
        }
        add(a0[i]-((1-hf*lm[k])*ph[i][j])*z[j]-((1-hf*lm[j])*ph[i][k])*z[k]);
        geo(H[k],2*a0[k],b[i]+2*o-g[i],16,40,8);
        for(int ss=32;ss<=160;ss+=32){T th=pt(ss*(K/32));add(2*o-g[i]+y[j]*((2*th*th)*b[i]+a0[k]-(2*th)*H[k]));}
        for(int st=1;st<=3;st++){
          T de=pt(st*K/8);
          E second=2*(1-de)*y[i]*b[i]+2*de*g[j]+de*de*(y[i]*a0[k]+2*o-g[j]);
          add(second);
          for(int ht=2;ht<=6;ht+=2){
            T th=pt(ht*K/2);
            add(th*th*y[j]*second+y[i]*(2*o-g[i]+y[j]*a0[k])-2*th*y[i]*y[j]*H[k]);
          }
        }
        E save=unit(19+i);
        T inv=one/(1-lm[k]);
        for(int ss=1;ss<=5;ss++)if(ss){
          T delta=pt(ss*K/16);
          E av=a0[j]-ph[j][k]*z[k];
          add(2*D*save-(2*delta*D*(ss>0?one:inv))*av+2*delta*y[j]*g[j]+delta*delta*(inv*((1+2*y[j])*o-y[j]*g[j])-m));
        }
        E beta=q+zeta-p2[k]-b[k]-a0[i]-a0[j]+z[k]+save,uk=w[k]*o+t*beta;
        E G=unit(16+i);
        T gr=pt(6*K);
        if(y[i].a>0)for(int st=1;st<21;st++){
           T v(st);gr=pt(mn(gr.b,((3+v*v+T(2)/low(y[i]))/(2*v)).b));
        }
        T boundg=top((2+gr+zmax[i])*y[i]*r[i]);
        add(boundg*z[i]-G);
        E sprev=unit(19+k);
        E aeff=a0[i]-ph[i][j]*z[j];
        for(int st=1;st<=4;st++){
           T hth=pt(st*K/2);
           add((2*y[i]+lm[i]+hf*hth*lm[i]*(1+2*y[i]-pt(m0)))*r[i]*z[i]+(t/(1-lm[j]))*((one/hth)*sprev+lm[i]*aeff)-G);
        }

        T lcap=pt(32*K);
        if(l[i].a>0)lcap=cap(lm[i]/low(l[i]),32*K);
        add((r[i]*y[i]*lcap)*((2+zmax[i])*o+g[i])-G);
        E pv=(2*(2*y[i]+lm[i])*r[i])*z[i]-G,dv=unit(16+j);
        add(pv);
        E kbase=4*t*e;
        E other=t*a0[j]+w[k]*(2*o-g[i]);
        for(int st=1;st<=3;st++){
           T am=pt(st*K/2);
           geo(Q[k]-hf*am*pv-(hf/am)*dv,kbase,other,24,264,48);
        }
        E xi=4*q-c-H[k]-Cb-3*b[k]+J-r2[i]-r2[j]+corr[i]+corr[j]+2*zeta-2*p2[k];
        for(int s=2;s<=34;s+=3){
           T theta=pt(s*(K/64));
           T rate=mhi*(1-theta)-theta*(1-lm[k]);
           add((theta*(theta+(3*theta-2)*w[k]))*o+(theta*t)*(theta*xi-2*beta)+rate*G);
        }
        for(int ss=1;ss<=1;ss++)if(ss&&y[i].a>0&&S.a>0){
           T delta=pt(ss*K/8),f=1-delta;
           for(int st=8;st<=24;st+=8){
              T th=pt(st*K/64);
              T rate=mhi*(1-th)-th*(1-lm[k]);
              T fa=1-delta*T(K,inv.b);
              E aft=delta*delta*(inv*((1+2*y[i])*o+y[i]*g[i])-m)-2*delta*y[i]*g[i];
              add((th*(th+(3*th-2)*w[k]))*o+(th*t)*(th*xi-2*beta+2*delta*(ss>0?one:inv)*(a0[i]-ph[i][k]*z[k]))+rate*fa*fa*G+(th/S)*aft);
           }
        }
        T P=top(2*(2+gr+zmax[i])*w[k]*r[i]);
        for(int s=3;s<=36;s+=5){
           T th=pt(s*(K/32));add((th*th)*z[i]+P*o-(2*th)*uk);
        }
        geo(Q[k],2*K0*(a0[j]-ph[j][k]*z[k]-save),(1+2*y[i])*o-m-y[i]*g[i]-pt(m0)*l[k]*z[k],16,96,16);
        geo(y[k]*Q[k],2*y[k]*(o-l[k]*z[k]-m),K0*(y[k]*a0[j]+2*o-g[i]-pt(m0)*y[k]*ph[j][k]*z[k]),16,96,16);
      }
      m0=before;mhi=old;double score=simplex(split);
      if(score<0)return true;
      log->score=score;log->stats[7]=piv;
      for(int i=0;i<N;i++)log->vars[i]=ans[i];
      return false;
   };
   return test(mode);
 }
 bool cover(Box &b,int orient,I limit,int depth,Box band,int mode){
    log->stats[5]=mx(log->stats[5],depth);
    if(depth>=2&&solve(b,orient,band,mode))return true;
    if(log->stats[0]>=limit||depth>=65){
       for(int i=0;i<3;i++){log->box[i]=b.l[i];log->box[i+3]=b.h[i];}
       log->stats[6]=orient+1;return false;
    }
    int j=0,kk=0;
    double rr=-1.,dd=-1.;
    for(int k=0;k<3;k++){
       double weight=k==0?1.25:k==1?1.:.9;
       double r=weight*(b.h[k]-b.l[k])/(b.h[k]+K*.22);
       if(r>rr){rr=r;j=k;}
       double d=(band.h[k]-band.l[k])/(band.h[k]+.14*K);
       if(d>dd){dd=d;kk=k;}
    }
    if(mode==2&&rr<=.072){
       return cover(b,orient,limit,depth+1,band,0)&&cover(b,orient,limit,depth+1,band,1);
    }
    if(rr<.06*dd){
       I l=band.l[kk],h=band.h[kk],t=(l+h)/2;
       if(l==0&&h>K/4)t=K/8;
       if(l==t){log->stats[6]=9;return false;}
       band.h[kk]=t;
       if(!cover(b,orient,limit,depth+1,band,mode))return false;
       band.h[kk]=h;band.l[kk]=t;
       return cover(b,orient,limit,depth+1,band,mode);
    }
    I l=b.l[j],h=b.h[j],t=(l+h)/2;
    if(l==t){for(int i=0;i<3;i++){log->box[i]=b.l[i];log->box[i+3]=b.h[i];}log->stats[6]=9;return false;}
    b.h[j]=t;
    if(!cover(b,orient,limit,depth+1,band,mode))return false;
    b.h[j]=h;b.l[j]=t;
    if(!cover(b,orient,limit,depth+1,band,mode))return false;
    b.l[j]=l;
    return true;
 }
};

// The certificate comprises the union of the 496 closed boxes. Passing
// a number between 0 and 495 verifies one box. All must be certified.
int main(int argc,char **argv){
  int first=0,last=496;
  if(argc>2)return 2;
  if(argc==2){
    char* tail=nullptr;long index=strtol(argv[1],&tail,10);
    if(!argv[1][0]||*tail||index<0||index>=496)return 2;
    first=(int)index;last=first+1;
  }
  I boxes=0,cuts=0,certs=0,depth=0;
  for(int a=first;a<last;a++){
    int orient=a%2,ip=(a/2)%2,iu=(a/4)%4,iy=a/16+1;
    Box b{{iy*K/8,iu*K/4,ip*K/2},{(iy+1)*K/8,(iu+1)*K/4,(ip+1)*K/2}};
    Box band{{0,0,0},{K,K,K}};
    LP lp;Data log{};lp.log=&log;
    if(!lp.cover(b,orient,5000000,0,band,2)||log.stats[6]){
      fprintf(stderr,"Unresolved %d, %lld boxes, [%lld,%lld,%lld] to [%lld,%lld,%lld]\n",
              a,log.stats[0],b.l[0],b.l[1],b.l[2],b.h[0],b.h[1],b.h[2]);
      return 1;
    }
    printf("PASS %d %lld %lld %lld %lld\n",a,log.stats[0],log.stats[1],log.stats[4],log.stats[5]);
    fflush(stdout);
    boxes+=log.stats[0];cuts+=log.stats[1];certs+=log.stats[4];
    depth=mx(depth,log.stats[5]);
  }
  if(argc==1)printf("ALL 496 BOXES CERTIFIED, evaluations %lld, direct %lld, dual %lld, depth %lld\n",boxes,cuts,certs,depth);
  return 0;
}
