// Certified infeasibility using a dyadic interval LP and a rational dual test.
// The floating-point simplex suggests nonnegative combinations only.
#include <stdio.h>
using I=long long;using Z=__int128;
static_assert(sizeof(I)>=8 && sizeof(Z)>=16, "wide integers required");
static_assert((Z(-3)>>1)==-2, "arithmetic signed right shift required");
constexpr int BITS=25,N=13,M=330;constexpr I K=I(1)<<BITS;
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
 I stats[16],box[6];double score,vars[16];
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
     double w=d[n][j]/norm[i]*double(1LL<<42);
     if(!(w>0&&w<double(1LL<<55)))continue;
     I p=(I)w;
     for(int k=0;k<=N;k++)v[k]+=Z(p)*a[i][k];
   }
   Z err=0;
   // a<=10,b<=4,nu<=10,c<=1,e<=2,J<=24
   for(int k=0;k<N;k++)if(v[k]>0)err+=v[k]*(k<3?10:k<6?4:k<9?10:k==9?1:k==10?2:24);
   return v[N]+err<0;
 }
 double simplex(){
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
   for(piv=0;piv<750;piv++){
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
   double res=d[n][N+1]-2.;
   if(dual()){++log->stats[4];return -1.;}
   for(int j=0;j<=N;j++)ans[j]=0;
   for(int i=0;i<n;i++)if(bas[i]<=N)ans[bas[i]]=d[i][N+1];
   return res>=0?res:1.-res;
 }

 bool solve(const Box& box,int orient){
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
   I m0=mx((K/10),mx((Y+S+D).a/4,(Y-pt(9*K/2)*D).a/2-1));
   I m1=mn(K,((Y+pt(5*K/4)*D).b+1)/2);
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
   E H[3],R[3],Q[3],m=hf*(Y*o+D*(q-A));
   for(int i=0;i<2;i++)H[i]=unit(11+i)-a0[i]-o-hf*b[i+1];
   H[2]=2*q+c-H[0]-H[1];
   for(int i=0;i<3;i++){
      R[i]=(1-w[i])*o+t*(H[i]-Cb+b[i]-c);
      Q[i]=w[i]*o+t*(q-b[i]);
   }
   T maxL[3],mhi=pt(m1);
   I big=0;
   for(int i=0;i<3;i++){maxL[i]=pt(mn(K-m0,mn(10*l[i].b,4*y[i].b)));big=mx(big,maxL[i].b);}
   auto test=[&](I ceiling,int selected,I threshold){
      n=0;
      T lm[3],zmax[3];E p0;
      for(int i=0;i<3;i++){
         lm[i]=pt(mn(maxL[i].b,ceiling));
         I bound=mn(4*K,10*h[i].b);
         if(y[i].a>0)bound=mn(bound,(lm[i]/low(y[i])).b);
         zmax[i]=pt(bound);
         p0=p0+l[i]*z[i];
      }
      if(selected>=0)add(l[selected]*z[selected]-pt(threshold)*o);
      add(10*o-A);add(4*o-Cb-4*c-2*e);add(o-m);add(m-2*D*q);
      add((pt(9*K/4))*m-S*(R[0]+R[1]+R[2]));
      add(o-m-pt(K-ceiling)*p0);
      geo(t*q,sigma*o+(t*t)*(q-A),c,12,60,4);
      geo(2*q+c,2*A,Cb+6*o,16,48,4);
      for(int i=0;i<3;i++){
        int j=(i+1)%3,k=(i+2)%3;
        add(R[k]);add(b[k]-h[k]*z[k]);add(A-z[k]);
        add(w[k]*o-t*b[k]);add(m-S*R[k]);
        add(lm[k]*o-l[k]*z[k]);add(o-m-l[k]*z[k]);
        add(a0[k]+hf*b[i]+o+H[k]);
        add(a0[i]-((1-hf*lm[k])*ph[i][j])*z[j]-((1-hf*lm[j])*ph[i][k])*z[k]);
        geo(H[k],2*a0[k],b[i]+2*o,12,44,4);
        for(int ss=32;ss<=176;ss+=12){T th=pt(ss*(K/32));add(2*o+y[j]*((2*th*th)*b[i]+a0[k]-(2*th)*H[k]));}
        E beta=q-b[k]-a0[i]-a0[j]+z[k],uk=w[k]*o+t*beta;
        E xi=4*q-c-H[k]-Cb-3*b[k];
        // g_i <= (2 y_i + upper lambda_i) t/(Y-y_i).
        T gi=top((2*y[i]+lm[i])*r[i]),gl=low(2*y[i]*r[i]);
        for(int s=2;s<=36;s+=(s<16?1:3)){
           T theta=pt(s*(K/64));
           T rate=mhi*(1-theta)-theta*(1-lm[k]);
           T g=rate.b>=0?gi:gl;
           add((theta*(theta+(3*theta-2)*w[k]))*o+(theta*t)*(theta*xi-2*beta)+rate*g*z[i]);
        }
        T P=top(2*(2+zmax[i])*w[k]*r[i]);
        for(int s=2;s<=48;s+=(s<12?1:4)){
           T th=pt(s*(K/32));add((th*th)*z[i]+P*o-(2*th)*uk);
        }
        geo(Q[k],2*K0*(a0[j]-ph[j][k]*z[k]),(1+2*y[i])*(o-l[k]*z[k])-m,12,100,8);
        geo(y[k]*Q[k],2*y[k]*(o-l[k]*z[k]-m),K0*(y[k]*a0[j]+2*o-(1+2*y[i])*y[k]*ph[j][k]*z[k]),12,108,12);
      }
      double score=simplex();
      if(score<0)return true;
      log->score=score;log->stats[7]=piv;log->stats[8]=ceiling;log->stats[9]=selected;
      for(int i=0;i<N;i++)log->vars[i]=ans[i];
      return false;
   };
   if(test(big,-1,0))return true;
   // Cover the box according to max lambda.
   I last=0;
   I caps[]={5*K/32,K/4,3*K/8,K};for(I cap0: caps){
      I next=mn(cap0,big);
      if(!last){
         if(next==big||!test(next,-1,0))return false;
      }else{
         for(int i=0;i<3;i++)if(maxL[i].b>last&&!test(next,i,last))return false;
      }
      if(next==big)return true;
      last=next;
   }
   return false;
 }
 bool cover(Box &b,int orient,I limit,int depth){
    log->stats[5]=mx(log->stats[5],depth);
    // The high-level prepartition has no proof obligations other than covering the box.
    if(depth>=6&&solve(b,orient))return true;
    if(log->stats[0]>=limit||depth>=64){
       for(int i=0;i<3;i++){log->box[i]=b.l[i];log->box[i+3]=b.h[i];}
       log->stats[6]=orient+1;return false;
    }
    int j=0;
    double rr=-1.;
    for(int k=0;k<3;k++){
       double weight=k==0?1.2:k==1?1.:.83;
       double r=weight*(b.h[k]-b.l[k])/(b.h[k]+K*.22);
       if(r>rr){rr=r;j=k;}
    }
    I l=b.l[j],h=b.h[j],t=(l+h)/2;
    if(l==t){for(int i=0;i<3;i++){log->box[i]=b.l[i];log->box[i+3]=b.h[i];}log->stats[6]=9;return false;}
    b.h[j]=t;
    if(!cover(b,orient,limit,depth+1))return false;
    b.h[j]=h;b.l[j]=t;
    if(!cover(b,orient,limit,depth+1))return false;
    b.l[j]=l;
    return true;
 }
};

// First coordinate in [1/8,4], then the two ratios in [0,1].
// Each slab is closed. Rejection or incomplete subdivision aborts the run.
int main(){
  static LP lp;
  I evaluations=0,certificates=0,empty=0,maxdepth=0;
  for(int s=0;s<2;s++){
    for(int j=1;j<=31;j++){
      Data r{};
      Box b{{j*K/8,0,0},{(j+1)*K/8,K,K}};
      lp.log=&r;
      if(!lp.cover(b,s,10000000,0) || r.stats[6]){
        printf("Unresolved: orientation %d, slab %d\n",s,j);
        return 1;
      }
      evaluations+=r.stats[0];
      empty+=r.stats[1];
      certificates+=r.stats[4];
      maxdepth=mx(maxdepth,r.stats[5]);
    }
    printf("Orientation %d: all 31 closed slabs covered.\n",s);
  }
  printf("Evaluations %lld, empty %lld, exact certificates %lld, depth %lld.\n",
         evaluations,empty,certificates,maxdepth);
  return 0;
}
